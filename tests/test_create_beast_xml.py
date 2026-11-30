import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

import numpy as np

from bin import sim
from bin.create_beast_xml import create_beast_xml
from bin.log_to_fasta import convert_fasta
from bin.subsample import subsample_log


ASSETS = Path(__file__).resolve().parents[1] / "assets"


class BeastXmlTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.log = self.directory / "simulation.tsv"
        with patch.object(sim, "rng", np.random.default_rng(41)):
            sim.run_simulation(size=20, target_cells=64, birth_rate=1, death_rate=0, log_file=self.log)
        sampled = subsample_log(self.log, n=12, seed=42)
        self.survivors = sampled.loc[sampled["death_date"].eq(sampled["death_date"].max())]
        survivors_file = self.directory / "survivors.tsv"
        self.survivors.to_csv(survivors_file, sep="\t", index=False)
        self.fasta = convert_fasta(survivors_file, self.directory / "sampled.fasta")

    def make_xml(self, template_name, output_name):
        output = create_beast_xml(
            self.fasta, simulation_log=self.log, output_path=self.directory / f"{output_name}.xml",
            template_path=ASSETS / template_name, chain_length=100, log_every=20,
        )
        return ET.parse(output).getroot()

    def test_alignment_clock_calibration_and_file_names(self):
        root = self.make_xml("SDEVO_template.xml", "sdevo")
        self.assertEqual(len(root.findall("data/sequence")), len(self.survivors))
        self.assertEqual(
            {sequence.get("value") for sequence in root.findall("data/sequence")},
            set(self.survivors["seq"]),
        )
        clock = root.find(".//branchRateModel")
        self.assertEqual(clock.get("spec"), "sdevo.bdmm.BdmmStateClock")
        self.assertIsNotNone(clock.find("typedTree"))
        global_rate = clock.find("parameter[@name='clock.rate']")
        self.assertEqual(global_rate.get("estimate"), "false")
        self.assertGreater(float(global_rate.text), 0)
        self.assertEqual(root.find("run").get("chainLength"), "100")
        self.assertTrue(all(logger.get("logEvery") == "20" for logger in root.iter("logger")))
        filenames = {logger.get("fileName") for logger in root.iter("logger") if logger.get("fileName")}
        self.assertEqual(filenames, {"sdevo.log", "sdevo.trees", "sdevo.typed.trees", "sdevo.typed.node.trees", "sdevo.traj"})

    def test_strict_clock_preserves_the_bdmm_prior_and_typed_tree_logging(self):
        sdevo = self.make_xml("SDEVO_template.xml", "sdevo")
        strict = self.make_xml("Strict_Clock_template.xml", "strict")
        clock = strict.find(".//branchRateModel")
        self.assertEqual(clock.get("spec"), "beast.evolution.branchratemodel.StrictClockModel")
        self.assertIsNone(clock.get("relativeClockRates"))
        self.assertIsNone(clock.get("normalize"))
        self.assertIsNone(clock.find("typedTree"))
        self.assertEqual(
            clock.find("parameter[@name='clock.rate']").text,
            sdevo.find(".//branchRateModel/parameter[@name='clock.rate']").text,
        )
        self.assertIsNotNone(strict.find(".//distribution[@spec='bdmmprime.distribution.BirthDeathMigrationDistribution']"))
        self.assertIsNotNone(strict.find(".//logger[@fileName='strict.typed.node.trees']"))
        for root in (sdevo, strict):
            values = root.find(".//rhoSampling/parameter[@name='values']").text
            self.assertEqual(len(values.split()), 2)

    def test_template_estimation_flags_are_preserved(self):
        template = ET.parse(ASSETS / "SDEVO_template.xml")
        root = template.getroot()
        root.find(".//branchRateModel/parameter[@name='clock.rate']").set("estimate", "true")
        root.find(".//parameter[@id='birthRateCanonical.t:log_eden_subsampled']").set("estimate", "false")
        template_path = self.directory / "custom_template.xml"
        template.write(template_path)
        output = create_beast_xml(
            self.fasta, simulation_log=self.log, template_path=template_path,
            output_path=self.directory / "custom.xml",
        )
        generated = ET.parse(output).getroot()
        self.assertEqual(generated.find(".//branchRateModel/parameter[@name='clock.rate']").get("estimate"), "true")
        self.assertEqual(generated.find(".//parameter[@id='birthRateCanonical.t:sampled']").get("estimate"), "false")


if __name__ == "__main__":
    unittest.main()
