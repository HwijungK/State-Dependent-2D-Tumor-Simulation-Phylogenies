#!/usr/bin/env python

"""Simulate Eden cell growth interactively or from a JSON run configuration.

Examples, run from the project directory:
    python sim.py --run-index 0
    python sim.py --config config/eden_runs.json --run-index 1
"""

import argparse
import json
from typing import Literal
import numpy as np
import pandas as pd
from pathlib import Path
import ast
from itertools import permutations

DATA_DIR = Path(__file__).resolve().parent / "data"
DEFAULT_CONFIG = Path(__file__).resolve().parent / "config" / "eden_runs.json"

rng = np.random.default_rng(41)
CellState = Literal["edge", "center"]
CellAction = Literal["death", "birth", "skip"]


class Cell:
    def __init__(self, cell_id: int, parent_id: int | None,
                 state: CellState,
                 x: int, y: int, birth_date: int, generation: int,
                 death_rate: float, birth_rate: float,
                 mutations: set[int]):
        self.cell_id = cell_id
        self.parent_id = parent_id
        self.state = state
        self.x, self.y = x, y
        self.birth_date = birth_date
        self.generation = generation
        self.death_rate = death_rate
        self.birth_rate = birth_rate
        self.mutations = mutations

    def choose_action(self) -> CellAction:
        """Choose an action based on cells birth, death probability. returns "birth", "death", or "skip". returning "birth"
        does not mean the cell multiplies, it may be in a state (surrounded state) where it can't reproduce (under certain models)"""
        if rng.random() < self.death_rate:
            return "death"
        elif rng.random() < self.birth_rate:
            return "birth"
        return "skip"


class World:
    """Simulate cell growth and write lifetime and per-update TSV logs.

    ``update_log_file`` defaults to ``<log_file stem>_updates.tsv`` beside the
    lifetime log. Each row records the state immediately before a processed
    action and whether that action successfully divided the cell.
    """

    def __init__(self, size: int = 100,
                 time_step_hours: float = 2.0,
                 target_cells: int = 1000,
                 growth_model: Literal["boundary", "unrestricted"] = "boundary",
                 mutation_rate: float = 1.0,
                 log_file: str | Path | None = None,
                 update_log_file: str | Path | None = None):

        # check if inputs make sense
        if size < 1 or target_cells < 1:
            raise ValueError("size and target_cells must be positive")

        if mutation_rate < 0 or mutation_rate > 1:
            raise ValueError(
                f"`mutation_rate` must be a float between [0, 1], but {mutation_rate} was given")

        if growth_model not in ("boundary", "unrestricted"):
            raise ValueError("growth model must be either boundary or unrestricted")

            # if the matrix is not enuf to even reach target_cells
        if target_cells > size * size:
            raise ValueError(
                "the matrix has too few positions compared to the upper limit set by target_cells")

        # if Path(log_file).is_file():
        #     raise ValueError("Log File Already Exists, Aborting")

        self.cell_count = 0
        self.size = size
        self.grid = np.full((size, size), None, dtype = Cell)

        # each cell is given a unique identifying ID, that starts from 1 and goes up
        self.next_id = 1

        # to track sim time --> can print out for extra detail if needed/want
        self.step = 0
        self.time_step_hours = time_step_hours

        # to know when to stop sim (default being 1000 like in the paper)
        self.target_cells = target_cells

        # type of model to use --> boundary means don't push to make space when the 8 surrounding cells are filled, unrestricted means do that
        self.growth_model = growth_model

        # mutations follows a Jukes-Cantor Model (equal nucleotide frequency, independent mutation rate at each position, equal substitution rates between any 2 nucleotides)
        # and an infinite site assumption (a specific base is only ever mutated once -> one strain cannot mutate a base twice AND 2 strains cannot independently mutate the same base
        # to implement infinite site assumption, whenever we create a mutation, we increase the size of the genome by 1, and mutate it (so it's impossible to mutate a previously added base)
        # mutations are stored in a set of bases i.e. {1, 5, 8} = this individual has a mutation in position 1, 5, 8
        #
        # next base position to add
        self.next_mutation_position = 1
        # probability of each daughter getting a mutation (1.0 in the paper)
        self.mutation_rate = mutation_rate

        # Store the default log in data, regardless of the working directory.
        self.log_file = DATA_DIR / "log_eden.tsv" if log_file is None else Path(log_file)
        # One row per actual cell update, including unsuccessful birth attempts.
        self.update_log_file = (
            self.log_file.with_name(f"{self.log_file.stem}_updates.tsv")
            if update_log_file is None else Path(update_log_file)
        )
        if self.update_log_file.resolve() == self.log_file.resolve():
            raise ValueError("log_file and update_log_file must be different files")
        self.log_file.parent.mkdir(parents = True, exist_ok = True)
        self.update_log_file.parent.mkdir(parents = True, exist_ok = True)
        with open(self.log_file, "w") as file:
            file.write("id\tparent_id\tgeneration\tbirth_date\tdeath_date\tmutations\tstates\tposition_x\tposition_y\n")
        with open(self.update_log_file, "w") as file:
            file.write("step\tid\tstates\taction\tdivided\n")

    def update(self):
        # after adding remove cell function (which happens when cell action is death), sometimes sim keeps running when there's already nothing
        # repetitive bc when there's nothing, the next step is also going to be nothing
        # stop returning if the above case or if it goes past the set upper limit on # of cells
        if self.cell_count >= self.target_cells or self.cell_count == 0:
            return

        # update self.step and self.time_hours accordingly
        self.step += 1

        # Every cell that exists at the start of update should be updated, in random order to not be biased
        cells = self._get_all_cells_shuffled()

        with open(self.update_log_file, "a") as update_log:
            for cell in cells:
                # State can change as earlier cells divide, die, or get pushed.
                state = self._get_cell_state(cell)
                cell.state = state
                action = cell.choose_action()
                divided = False

                match action:
                    case "death":
                        self.remove_cell(cell)
                    case "birth":
                        divided = self.birth_new_cell(cell)

                # Capture the pre-action state even if pushing changes the grid.
                update_log.write(
                    f"{self.step}\t{cell.cell_id}\t{state}\t{action}\t{int(divided)}\n")

                if self.cell_count >= self.target_cells:
                    break

    def _get_all_cells_shuffled(self):
        """Return a shuffled list of all currently alive cells"""
        cells = self.grid.flatten()
        cells = cells[cells != None]
        rng.shuffle(cells)
        return cells

    def _set_cell_at_position(self, cell: Cell):
        self.grid[cell.x, cell.y] = cell
        self.cell_count += 1

    def _get_cell_state(self, cell: Cell) -> CellState:
        """A cell is edge if any cardinal ray to the boundary contains at most one other cell."""
        for dx, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            x, y = cell.x + dx, cell.y + dy
            occupied = 0
            while 0 <= x < self.size and 0 <= y < self.size:
                if self.grid[x, y] is not None:
                    occupied += 1
                    if occupied > 1:
                        break
                x += dx
                y += dy

            if occupied <= 1:
                return "edge"

        return "center"

    def _get_next_cell_id(self):
        """return next unused id number and increment counter"""
        self.next_id += 1
        return self.next_id - 1

    def birth_new_cell(self, parent: Cell) -> bool:
        """Replace the parent with two daughters; return whether division succeeds."""
        parent.state = self._get_cell_state(parent)
        empty_neighboring_indices: list[tuple[int, int]] = []
        for x in range(parent.x - 1, parent.x + 2):
            for y in range(parent.y - 1, parent.y + 2):
                if x == parent.x and y == parent.y:
                    continue
                if x < 0 or y < 0 or x >= self.size or y >= self.size:
                    continue
                if self.grid[x, y] is None:
                    empty_neighboring_indices.append((x, y))

        cell_position: tuple[int, int] | None
        if empty_neighboring_indices:
            cell_position = empty_neighboring_indices[rng.integers(len(empty_neighboring_indices))]
        elif self.growth_model == "boundary":
            # if boundary, u can't do anything abt it
            return False
        else:
            # if unrestricted, make space by pushing surroundings
            cell_position = self.push_to_make_space(parent)

            if cell_position is None:
                return False

        # A successful division ends the parent's lifetime and starts two new lifetimes.
        self.remove_cell(parent)
        daughter_positions = ((parent.x, parent.y), cell_position)
        for position in daughter_positions:
            # Both daughters inherit the parent's mutations and can independently gain a new one.
            daughter_mutations = parent.mutations.copy()
            if rng.random() < self.mutation_rate:
                daughter_mutations.add(self.next_mutation_position)
                self.next_mutation_position += 1

            self._set_cell_at_position(Cell(
                cell_id = self._get_next_cell_id(), parent_id = parent.cell_id,
                state = "edge",
                x = position[0], y = position[1],
                birth_date = self.step,
                generation = parent.generation + 1,
                death_rate = parent.death_rate, birth_rate = parent.birth_rate,
                mutations = daughter_mutations
            ))

        # Assess the daughters after both are present on the grid.
        for x, y in daughter_positions:
            daughter = self.grid[x, y]
            daughter.state = self._get_cell_state(daughter)
        return True

    def seed_cell(self, x: int, y: int, birth_rate: float, death_rate: float):
        """Used at the start of the simulation to seed the founding cell"""
        self._set_cell_at_position(
            Cell(cell_id = self._get_next_cell_id(), parent_id = None, state = "edge",
                 x = x, y = y, birth_date = self.step, death_rate = death_rate,
                 generation = 1,
                 birth_rate = birth_rate,
                 mutations = set())
        )

    def remove_cell(self, cell: Cell, *,
                    final_state: CellState | None = None,
                    death_date: int | None = None):
        # On death, add a log of that cell (this will need to be changed if we want to store how a cell's position changes through time)
        if final_state is None:
            final_state = self._get_cell_state(cell)
        if death_date is None:
            death_date = self.step
        with open(self.log_file, "a") as file:
            file.write(
                f"{cell.cell_id}\t{cell.parent_id}\t{cell.generation}\t{cell.birth_date}\t{death_date}\t{cell.mutations}\t{final_state}\t{cell.x}\t{cell.y}\n")

        self.grid[cell.x, cell.y] = None
        self.cell_count -= 1

    def push_to_make_space(self, parent: Cell) -> tuple[int, int] | None:
        # output of None meaning it failed to make space --> reached matrix limits
        # 8 lattice directions, including diagonals
        directions = [
            (dx, dy)
            for dx in (-1, 0, 1)
            for dy in (-1, 0, 1)
            if (dx, dy) != (0, 0)
        ]

        dx, dy = directions[rng.integers(len(directions))]

        x = parent.x + dx
        y = parent.y + dy

        occupied_positions: list[tuple[int, int]] = []

        # find first empty position in chosen direction
        while True:
            if x < 0 or y < 0 or x >= self.size or y >= self.size:
                # raise RuntimeError("pushing reached grid boundary, u can try again w/ larger grid inputs")
                return None

            if self.grid[x, y] is None:
                break

            occupied_positions.append((x, y))

            x += dx
            y += dy

        # do in reverse to move farthest cell first so that everything moves cleanly/no overlap
        for old_x, old_y in reversed(occupied_positions):
            cell = self.grid[old_x, old_y]

            new_x = old_x + dx
            new_y = old_y + dy

            self.grid[new_x, new_y] = cell
            self.grid[old_x, old_y] = None

            cell.x = new_x
            cell.y = new_y

        # this neighboring position now empty and birth_new_cell() will put the cell in this empty slot
        return parent.x + dx, parent.y + dy

    def generate_strands(self):
        """
        Uses information in log file and appends a generated DNA sequence to it. Updates the log file
        :return:
        Dataframe of log with new column.
        """
        df = pd.read_csv(
            self.log_file, sep = '\t',
            dtype = {"id": "string", "parent_id": "string", "generation": "int", "birth_date": "int",
                     "death_date": "int", "states": "string", "position_x": "int", "position_y": "int"}
        )
        df['mutations'] = df['mutations'].apply(ast.literal_eval)
        seq_length = max(
            (max(x, default = 0) for x in df["mutations"]),
            default = 0,
        )

        bases = ["A", "T", "G", "C"]
        perms = list(permutations(bases, r = 2))
        mapping = {
            i: perms[rng.integers(0, len(perms))]
            for i in range(1, seq_length + 1)
        }

        def make_sequence(mutations: set[int]) -> str:
            return "".join(
                mapping[i][1] if i in mutations else mapping[i][0]
                for i in range(1, seq_length + 1)
            )

        df['seq'] = df['mutations'].map(make_sequence)

        # Write result to logfile
        df.to_csv(self.log_file, sep = "\t", index = False)
        return df

    def end_sim(self):
        """Snapshot final states, then log survivors at the final step plus one."""
        cells = self._get_all_cells_shuffled()
        for cell in cells:
            cell.state = self._get_cell_state(cell)

        for cell in cells:
            self.remove_cell(cell, final_state = cell.state, death_date = self.step + 1)

        self.generate_strands()


def run_simulation(
    *,
    size: int = 100,
    time_step_hours: float = 2.0,
    target_cells: int = 1000,
    growth_model: Literal["boundary", "unrestricted"] = "boundary",
    mutation_rate: float = 1.0,
    log_file: str | Path | None = None,
    update_log_file: str | Path | None = None,
    birth_rate: float = 0.5,
    death_rate: float = 0.1,
) -> World:
    """Seed the center and run until the target is reached, restarting on extinction.

    Run without visualization, printing, or delays. As in eden.ipynb, finish
    with end_sim() to log survivors and generate DNA sequences. The returned
    world is finalized: its grid is empty and its TSV logs contain the results.
    Each restart resets the world and both logs while continuing the RNG stream.
    Relative log paths are interpreted from the current working directory.
    """
    if not 0 <= birth_rate <= 1 or not 0 <= death_rate <= 1:
        raise ValueError("birth_rate and death_rate must be between 0 and 1")

    while True:
        world = World(
            size=size,
            time_step_hours=time_step_hours,
            target_cells=target_cells,
            growth_model=growth_model,
            mutation_rate=mutation_rate,
            log_file=log_file,
            update_log_file=update_log_file,
        )
        center = world.size // 2
        world.seed_cell(x=center, y=center, birth_rate=birth_rate, death_rate=death_rate)
        while 0 < world.cell_count < world.target_cells:
            world.update()
        if world.cell_count >= world.target_cells:
            world.end_sim()
            return world


# Helper Functions
def visualize_world(world: World):
    """hacky way to visualize each world grid"""
    grid = world.grid
    for row in grid:
        print(" ".join(["." if x is None else "E" if world._get_cell_state(x) == "edge" else "C" for x in row]), flush = True)
    for row in grid:
        print("  ".join(["..." if x is None else f"{x.cell_id:03d}" for x in row]), flush = True)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Run one Eden simulation from a JSON array of parameters.")
    parser.add_argument(
        "--config", type=Path, default=DEFAULT_CONFIG,
        help="JSON array of run parameter objects (default: %(default)s)",
    )
    parser.add_argument(
        "--run-index", type=int, default=0,
        help="zero-based index of the run to execute (default: %(default)s)",
    )
    args = parser.parse_args(argv)
    try:
        runs = json.loads(args.config.read_text())
        if not isinstance(runs, list) or not runs:
            raise ValueError("The config must contain a nonempty JSON array of run objects.")
        if not 0 <= args.run_index < len(runs):
            raise ValueError(f"run-index must be between 0 and {len(runs) - 1}.")
        parameters = runs[args.run_index]
        if not isinstance(parameters, dict):
            raise ValueError("The selected run must be a JSON object of simulation parameters.")
        world = run_simulation(**parameters)
    except (OSError, ValueError, TypeError) as error:
        parser.error(str(error))
    print(f"Simulation finished after {world.step} ticks.")
    print(f"Wrote {world.log_file} and {world.update_log_file}")


if __name__ == "__main__":
    main()
