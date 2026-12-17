"""Check the offline launcher's JVM and application arguments without Nextflow."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


class OfflineLauncherTest(unittest.TestCase):
    def test_java_arguments(self):
        with tempfile.TemporaryDirectory(prefix="offline runtime ") as tmp:
            root = Path(tmp).resolve()
            program = root / "nextflow-offline"
            shutil.copy(Path(__file__).resolve().parents[1] / "site" / program.name, program)
            java = root / "jdk/bin/java"
            java.parent.mkdir(parents=True)
            java.write_text(r"""#!/bin/sh
test -z "$JAVA_TOOL_OPTIONS$JDK_JAVA_OPTIONS$_JAVA_OPTIONS" || exit 1
printf '%s\0' "$@"
""")
            java.chmod(0o755)
            jar = root / "nextflow-25.10.2-one.jar"
            jar.write_text("fixture")
            manifest = root / "plugins/nf-schema-2.5.1/classes/META-INF/MANIFEST.MF"
            manifest.parent.mkdir(parents=True)
            manifest.write_text("Manifest-Version: 1.0\n")

            env = {"HOME": tmp, "NXF_HOME": tmp, "NXF_TEMP": tmp, "PATH": "/usr/bin:/bin"}
            args = ["-C", "config with spaces", "run", "main.nf", "-offline", "*", ""]
            output = subprocess.check_output([program, *args], env=env, cwd=root, timeout=10)
            argv = output.decode().split("\0")[:-1]
            split = argv.index("-jar")
            self.assertEqual(argv[split + 1:], [str(jar), *args])
            packages = ["java.util", "java.lang"]
            packages.extend(f"sun.net.www.protocol.{p}" for p in ("ftp", "http", "https", "file"))
            self.assertCountEqual(
                [a for a in argv[:split] if a.startswith("--add-opens")],
                [f"--add-opens=java.base/{p}=ALL-UNNAMED" for p in packages],
            )


if __name__ == "__main__":
    unittest.main()
