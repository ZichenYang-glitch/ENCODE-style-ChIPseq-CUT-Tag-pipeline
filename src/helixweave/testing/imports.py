"""Static boundary check for plugin source files."""

import ast
from pathlib import Path


_LOADERS = {
    "builtins": {"__import__"},
    "importlib": {"import_module"},
    "importlib.util": {"spec_from_file_location"},
}


def _argument(call, position, keyword):
    if len(call.args) > position:
        return call.args[position]
    return next((kw.value for kw in call.keywords if kw.arg == keyword), None)


def _literal_string(node):
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    raise ValueError


def _targets(node, loaders):
    if isinstance(node, ast.Import):
        return [alias.name for alias in node.names]
    if isinstance(node, ast.ImportFrom) and not node.level:
        return [f"{node.module}.{alias.name}" for alias in node.names]
    if not isinstance(node, ast.Call):
        return []
    loader = loaders.get(ast.unparse(node.func).split(".")[-1])
    if loader is None:
        return []
    if (
        loader == "spec_from_file_location"
        or any(kw.arg is None for kw in node.keywords)
        or any(isinstance(arg, ast.Starred) for arg in node.args)
    ):
        raise ValueError
    module = _literal_string(_argument(node, 0, "name"))
    if module.startswith("."):
        raise ValueError
    if loader == "__import__":
        level = _argument(node, 4, "level")
        if level is not None and not (
            isinstance(level, ast.Constant) and level.value == 0
        ):
            raise ValueError
        members = _argument(node, 3, "fromlist")
        if members is not None:
            if not isinstance(members, (ast.List, ast.Tuple)):
                raise ValueError
            if members.elts:
                return [f"{module}.{_literal_string(item)}" for item in members.elts]
    return [module]


def check_plugin_imports(path: Path, *, testing: bool = False) -> None:
    """Reject private HelixWeave imports in a Python file or source tree."""
    paths = sorted(path.rglob("*.py")) if path.is_dir() else (path,)
    public = {"sdk", "testing"} if testing else {"sdk"}
    for source in paths:
        tree = ast.parse(source.read_text(encoding="utf-8"))
        loaders = {name: name for names in _LOADERS.values() for name in names}
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module in _LOADERS:
                for alias in node.names:
                    if alias.name in _LOADERS[node.module]:
                        loaders[alias.asname or alias.name] = alias.name
        for node in ast.walk(tree):
            try:
                modules = _targets(node, loaders)
            except ValueError:
                raise AssertionError(
                    f"{source.name}:{node.lineno}: unverifiable plugin import"
                ) from None
            for module in modules:
                root, _, suffix = module.partition(".")
                if root == "encode_pipeline" or (
                    root == "helixweave" and suffix.split(".")[0] not in public
                ):
                    raise AssertionError(
                        f"{source.name}:{node.lineno}: private plugin import"
                    )
