"""Static boundary check for plugin source files."""

import ast
from pathlib import Path


def check_plugin_imports(path: Path, *, testing: bool = False) -> None:
    """Reject private HelixWeave imports in a Python file or source tree."""
    paths = sorted(path.rglob("*.py")) if path.is_dir() else (path,)
    public = {"sdk", "testing"} if testing else {"sdk"}
    for source in paths:
        tree = ast.parse(source.read_text(encoding="utf-8"))
        dynamic_loaders = {"__import__", "import_module"}
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module in {
                "builtins",
                "importlib",
            }:
                for alias in node.names:
                    if alias.name in {"__import__", "import_module"}:
                        dynamic_loaders.add(alias.asname or alias.name)
        for node in ast.walk(tree):
            modules = []
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and not node.level:
                modules = [node.module or ""]
                if node.module == "helixweave":
                    modules = [f"helixweave.{alias.name}" for alias in node.names]
            elif isinstance(node, ast.Call) and node.args:
                name = ast.unparse(node.func).split(".")[-1]
                arg = node.args[0]
                if (
                    name in dynamic_loaders
                    and isinstance(arg, ast.Constant)
                    and isinstance(arg.value, str)
                ):
                    modules = [arg.value]
            for module in modules:
                root, _, suffix = module.partition(".")
                if root == "encode_pipeline" or (
                    root == "helixweave" and suffix.split(".")[0] not in public
                ):
                    raise AssertionError(
                        f"{source.name}:{node.lineno}: private plugin import"
                    )
