"""Import-boundary tests for planning modules and the public SDK architecture."""

import ast
from importlib.util import resolve_name
from pathlib import Path
import subprocess
import sys

import pytest


def test_planning_platform_does_not_import_forbidden_modules():
    before = set(sys.modules.keys())
    import encode_pipeline.platform.planning  # noqa: F401

    imported = set(sys.modules.keys()) - before
    forbidden = {"fastapi", "pydantic", "snakemake", "subprocess"}
    found = forbidden & imported
    assert not found, f"platform.planning imported forbidden modules: {found}"


def test_planning_service_does_not_import_forbidden_modules():
    before = set(sys.modules.keys())
    import encode_pipeline.services.planning  # noqa: F401

    imported = set(sys.modules.keys()) - before
    forbidden = {"fastapi", "pydantic", "snakemake", "subprocess"}
    found = forbidden & imported
    assert not found, f"services.planning imported forbidden modules: {found}"


SRC = Path(__file__).resolve().parents[2] / "src"
CORE = tuple(
    f"encode_pipeline.{package}"
    for package in ("platform", "services", "api", "cli", "persistence", "workers")
)
WORKFLOW_IDS = {
    "bulk-rnaseq",
    "encode-style-chipseq-cuttag-atac-mnase",
    "hitrac-preprocess",
}
# New third-party Core dependencies need review here so a previously unknown
# external plugin's private package cannot enter via a direct import.
EXTERNAL = {
    "alembic",
    "argon2",
    "fastapi",
    "jsonschema",
    "openai",
    "packaging",
    "pydantic",
    "redis",
    "rq",
    "sqlalchemy",
    "starlette",
    "typing_extensions",
    "uvicorn",
    "yaml",
}
FACADE_FORBIDDEN = {
    "encode_pipeline.platform",
    "encode_pipeline.testing",
    "encode_pipeline.services",
    "encode_pipeline.api",
    "encode_pipeline.persistence",
    "encode_pipeline.workers",
    "fastapi",
    "sqlalchemy",
    "redis",
    "rq",
}


def _doctor_imports(tree):
    """Resolve the CLI doctor's one computed import over its fixed dependency list."""
    targets = {}
    dependencies = ()
    for node in tree.body:
        if (
            isinstance(node, ast.Assign)
            and ast.unparse(node.targets[0]) == "RUNTIME_IMPORTS"
        ):
            dependencies = ast.literal_eval(node.value)
    for node in ast.walk(tree):
        if isinstance(node, ast.For) and ast.unparse(node.iter) == "RUNTIME_IMPORTS":
            for call in ast.walk(node):
                if (
                    isinstance(call, ast.Call)
                    and ast.unparse(call) == "_import_runtime_dependency(module)"
                ):
                    targets[call] = dependencies
        if (
            isinstance(node, ast.FunctionDef)
            and node.name == "_import_runtime_dependency"
        ):
            for call in ast.walk(node):
                if (
                    isinstance(call, ast.Call)
                    and ast.unparse(call) == "importlib.import_module(module)"
                ):
                    targets[call] = ()
    return targets


def _import_targets(tree, package, *, doctor=False):
    loaders = {
        name: name
        for name in ("__import__", "import_module", "spec_from_file_location")
    }
    resolved = _doctor_imports(tree) if doctor else {}
    if doctor:
        loaders["_import_runtime_dependency"] = "import_module"
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module in {
            "builtins",
            "importlib",
            "importlib.util",
        }:
            for alias in node.names:
                if alias.name in loaders:
                    loaders[alias.asname or alias.name] = loaders[alias.name]

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield node, alias.name
        elif isinstance(node, ast.ImportFrom):
            base = resolve_name("." * node.level + (node.module or ""), package)
            for alias in node.names:
                yield node, f"{base}.{alias.name}"
        elif isinstance(node, ast.Call):
            loader = loaders.get(ast.unparse(node.func).split(".")[-1])
            if loader is None:
                continue
            if node in resolved:
                for target in resolved[node]:
                    yield node, target
                continue
            if loader == "spec_from_file_location":
                yield node, "<file-based import>"
                continue
            args = {kw.arg: kw.value for kw in node.keywords}
            name = node.args[0] if node.args else args.get("name")
            if not isinstance(name, ast.Constant) or not isinstance(name.value, str):
                yield node, "<computed import>"
                continue
            target = name.value
            if target.startswith("."):
                anchor = node.args[1] if len(node.args) > 1 else args.get("package")
                if isinstance(anchor, ast.Constant) and isinstance(anchor.value, str):
                    target = resolve_name(target, anchor.value)
                elif isinstance(anchor, ast.Name) and anchor.id == "__package__":
                    target = resolve_name(target, package)
                else:
                    target = "<computed relative import>"
            yield node, target
            if loader == "__import__":
                fromlist = node.args[3] if len(node.args) > 3 else args.get("fromlist")
                if isinstance(fromlist, (ast.List, ast.Tuple)):
                    for member in fromlist.elts:
                        if isinstance(member, ast.Constant):
                            yield node, f"{target}.{member.value}"


def _workflow_id_literals(tree):
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and node.value in WORKFLOW_IDS:
            yield node
        if isinstance(node, ast.Compare):
            operands = [node.left, *node.comparators]
            if any(
                isinstance(expr, ast.Name)
                and expr.id == "workflow_id"
                or isinstance(expr, ast.Attribute)
                and expr.attr == "workflow_id"
                for expr in operands
            ):
                for expr in operands:
                    values = (
                        expr.elts
                        if isinstance(expr, (ast.Set, ast.Tuple, ast.List))
                        else [expr]
                    )
                    for value in values:
                        if (
                            isinstance(value, ast.Constant)
                            and isinstance(value.value, str)
                            and value.value
                        ):
                            yield value


@pytest.mark.parametrize("module", (*CORE, "helixweave"))
def test_sdk_architecture_boundaries(module):
    root = SRC.joinpath(*module.split("."))
    paths = sorted(root.rglob("*.py"))
    assert paths, root
    forbidden = {"encode_pipeline.adapters"}
    if module == "helixweave":
        forbidden.update(FACADE_FORBIDDEN)
    violations = []
    for path in paths:
        relative = path.relative_to(SRC)
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(relative))
        package = ".".join(relative.parent.parts)
        doctor = relative.as_posix() == "encode_pipeline/cli/local_platform.py"
        for node, target in _import_targets(tree, package, doctor=doctor):
            top = target.split(".", 1)[0]
            if top not in sys.stdlib_module_names | EXTERNAL | {
                "encode_pipeline",
                "helixweave",
            } or any(
                target == prefix or target.startswith(prefix + ".")
                for prefix in forbidden
            ):
                violations.append(f"{relative}:{node.lineno} imports {target}")
        if module in CORE:
            for node in _workflow_id_literals(tree):
                violations.append(f"{relative}:{node.lineno} hard-codes {node.value}")
    assert not violations, "\n" + "\n".join(sorted(set(violations)))


def test_public_imports_do_not_load_private_implementations():
    # A fresh interpreter also catches reverse dependencies via internal re-exports.
    probe = subprocess.run(
        [
            sys.executable,
            "-I",
            "-c",
            """
import sys
sys.path.insert(0, sys.argv[1])
import helixweave.sdk
import helixweave.testing
for name in sorted(sys.modules):
    if any(name == prefix or name.startswith(prefix + ".") for prefix in sys.argv[2:]):
        print(name)
""",
            str(SRC),
            *sorted(FACADE_FORBIDDEN | {"encode_pipeline.adapters"}),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert not probe.stdout.strip(), probe.stdout
