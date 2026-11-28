"""Snapshot the running conda environment without changing installed packages.

Run with Python from the environment to document. Existing output filenames are
retained for repository compatibility; the YAML name is detected by conda.
"""
import argparse
from importlib import metadata
import os
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("environment.heca.yml"))
    parser.add_argument("--requirements", type=Path, default=Path("requirements.heca.txt"))
    args = parser.parse_args()
    prefix = Path(sys.prefix)
    if not (prefix / "conda-meta").is_dir():
        parser.error("Run with Python from the conda environment to export.")
    candidates = [os.environ.get("CONDA_EXE"), shutil.which("conda"),
                  prefix.parent.parent / "Scripts" / "conda.exe",
                  prefix.parent.parent / "bin" / "conda"]
    conda = next((str(p) for p in candidates if p and Path(p).is_file()), None)
    if conda is None:
        parser.error("Cannot locate conda. Activate the intended environment first.")
    result = subprocess.run([conda, "env", "export", "--prefix", str(prefix), "--no-builds"],
                            capture_output=True, text=True, check=True)
    lines = [line for line in result.stdout.splitlines() if not line.startswith("prefix:")]
    if not any(line.startswith("name:") for line in lines):
        raise ValueError("Conda did not return an environment YAML specification.")
    packages = {d.metadata["Name"]: d.version for d in metadata.distributions() if d.metadata["Name"]}
    canonical = {name.lower().replace("_", "-"): version for name, version in packages.items()}
    missing = [name for name in ["scvi-tools", "torch"] if name not in canonical]
    header = [f"# Observed environment snapshot: {prefix.name}; Python {sys.version.split()[0]}.",
              "# Exported with conda --no-builds; includes conda/pip origins and platform-specific packages.",
              "# Installed software snapshot, not the original paper environment or a portable lockfile."]
    if missing:
        header.append("# Not installed in this snapshot: " + ", ".join(missing))
    args.output.write_text("\n".join(header + lines) + "\n", encoding="utf-8")
    args.requirements.write_text(
        f"# Installed Python distributions in {prefix.name}; platform-specific packages may need adjustment.\n"
        "# Companion inventory, not a substitute for conda native-library dependencies.\n"
        + "".join(f"{name}=={version}\n" for name, version in sorted(packages.items(), key=lambda x: x[0].lower())),
        encoding="utf-8")
    print("Exported environment:", prefix.name)
    print("Python:", sys.version.split()[0])
    print("Python distributions:", len(packages))
    print("Missing integration dependencies:", missing)
    print("Saved:", args.output, "and", args.requirements)


if __name__ == "__main__":
    main()
