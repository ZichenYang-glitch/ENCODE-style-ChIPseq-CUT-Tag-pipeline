"""Regenerate from clean inputs and include new and deleted files in drift checks."""

from pathlib import Path
import subprocess

from check_openapi import check as check_openapi
from gate import clean_generation, generated, tracked


def run():
    for path in generated():
        path.unlink()
    for config in tracked("sqlc.yaml", "sqlc.yml", "**/sqlc.yaml", "**/sqlc.yml"):
        subprocess.run(
            ["sqlc", "generate", "-f", config.name], cwd=config.parent, check=True
        )
    if Path("go.mod").exists():
        subprocess.run(["go", "generate", "./..."], check=True)
    check_openapi()
    subprocess.run(["npm", "run", "openapi:generate"], cwd="frontend", check=True)
    clean_generation()


if __name__ == "__main__":
    run()
