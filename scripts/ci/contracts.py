"""Regenerate from clean inputs and include new and deleted files in drift checks."""

import argparse
from pathlib import Path
import subprocess

from check_openapi import check as check_openapi
from gate import clean_generation, generated, tracked


def sqlc_configs():
    return tracked(*(f":(glob)**/sqlc.{ext}" for ext in ("yaml", "yml", "json")))


def generate_sqlc():
    for config in sqlc_configs():
        subprocess.run(
            ["sqlc", "generate", "-f", config.name], cwd=config.parent, check=True
        )


def run():
    for path in generated():
        path.unlink()
    generate_sqlc()
    if Path("go.mod").exists():
        subprocess.run(["go", "generate", "./..."], check=True)
    check_openapi()
    subprocess.run(["npm", "run", "openapi:generate"], cwd="frontend", check=True)
    clean_generation()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--detect-sqlc", action="store_true")
    if parser.parse_args().detect_sqlc:
        print("present=" + str(bool(sqlc_configs())).lower())
    else:
        run()
