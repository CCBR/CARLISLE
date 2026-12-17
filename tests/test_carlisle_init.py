import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("envsubst"), "requires envsubst")
class TestCarlisleInit(unittest.TestCase):
    def test_missing_template_stops_initialization(self):
        for mode in ("init", "reset"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                pipeline = root / "pipeline"
                shutil.copytree(
                    ROOT / "config",
                    pipeline / "config",
                    ignore=shutil.ignore_patterns("samples.tsv"),
                )
                shutil.copy2(ROOT / "carlisle", pipeline)
                shutil.copy2(ROOT / "VERSION", pipeline)
                (pipeline / "resources").mkdir()
                for name in ("cluster_biowulf.yaml", "tools_biowulf.yaml"):
                    shutil.copy2(ROOT / "resources" / name, pipeline / "resources")
                (pipeline / "workflow" / "scripts").mkdir(parents=True)
                workdir = root / "workdir"
                if mode == "reset":
                    workdir.mkdir()

                result = subprocess.run(
                    [
                        "bash",
                        str(pipeline / "carlisle"),
                        f"-m={mode}",
                        f"-w={workdir}",
                        f"-c={root / 'cache'}",
                    ],
                    capture_output=True,
                    text=True,
                    check=False,
                )

                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn(str(pipeline / "config" / "samples.tsv"), result.stderr)
                self.assertNotIn("Done Initializing", result.stdout)
                self.assertFalse((workdir / "config" / "samples.tsv").exists())
