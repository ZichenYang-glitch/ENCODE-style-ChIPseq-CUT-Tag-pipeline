"""Prepare a separate ENCODE Pack for site review. Never edit a deployment."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import yaml

PACK = Path(__file__).resolve().parents[1]
INVENTORY = "src/encode_pipeline/artifacts/artifact-inventory.yaml"
DEFAULT_VERSION = "1.0.0-alpha.5"
REFERENCE_CONTRACT = "encode-preview-v1"
SEMVER_RE = re.compile(
    r"^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)"
    r"(-[0-9A-Za-z-]+(\.[0-9A-Za-z-]+)*)?(\+[0-9A-Za-z-]+(\.[0-9A-Za-z-]+)*)?$"
)
IDENT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
RUNNER_ID_RE = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}$")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
DOCKER_IMAGE_RE = re.compile(r"^[a-z0-9][a-z0-9./:_-]*@sha256:([0-9a-f]{64})$")
FORBIDDEN_ENTRY_CHARS = (",", ":", "\r", "\n", "\x00")
SITE_PROFILE_KEYS = frozenset({
    "tablevalidator", "taskimages", "apptainerpath", "includenextflowconfig",
    "nextflowprofile", "endpoint", "profile", "runtime", "program", "entry",
    "image", "imagesha", "engine", "version", "config",
})
PROCTREE_CONFIG_KEYS = frozenset({"cgroupparent", "allowsubreaper", "grace"})


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_placeholder(value):
    return isinstance(value, str) and value.startswith("<") and ">" in value


def has_forbidden_chars(value, chars=("\r", "\n", "\x00")):
    return any(ch in value for ch in chars)


def unique_pairs(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate keys in JSON object")
    return obj


def load_json_object(path, label, expected_sha=None):
    try:
        raw = path.read_bytes()
        if expected_sha and hashlib.sha256(raw).hexdigest() != expected_sha:
            raise ValueError("PackLockSHA256 mismatch")
        data = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_pairs)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as error:
        raise ValueError(f"cannot read {label} {path}: {error}") from error
    if not isinstance(data, dict):
        raise ValueError(f"{label} must be a JSON object: {path}")
    return data


class ConfigLoader(yaml.SafeLoader):
    def compose_mapping_node(self, anchor):
        # Check explicit keys before PyYAML expands << merges. A local
        # override of an inherited default is a valid, unambiguous choice.
        node = super().compose_mapping_node(anchor)
        keys = [(key.tag, key.value) for key, _ in node.value if isinstance(key, yaml.ScalarNode)]
        if len(set(keys)) != len(keys):
            raise ValueError("duplicate YAML keys in --config")
        return node


def selected_resources(path, reference, native):
    try:
        config = yaml.load(path.read_text(), Loader=ConfigLoader)
    except (UnicodeError, yaml.YAMLError):
        raise ValueError("invalid YAML in --config") from None
    resources = config.get("genome_resources") if isinstance(config, dict) else None
    resource = resources.get(reference) if isinstance(resources, dict) else None
    if not isinstance(resource, dict) or "effective_genome_size" not in resource:
        raise ValueError(f"missing genome_resources for the selected reference {reference!r}")

    # Match the 0.4.1 resource schema without importing or running the checkout.
    paths = ("blacklist", "chrom_sizes", "gtf", "reference_fasta")
    if resource.keys() - {*paths, "effective_genome_size", "organelle_chroms"}:
        raise ValueError("unknown fields in selected genome_resources")
    size = resource["effective_genome_size"]
    if size not in ("hs", "mm") and not (type(size) is int and size > 0):
        raise ValueError("genome_resources.effective_genome_size must be hs, mm or a positive integer")
    chroms = resource.get("organelle_chroms", [])
    if (not isinstance(chroms, list) or not all(isinstance(c, str) and c.strip() for c in chroms)
            or len(set(chroms)) != len(chroms)):
        raise ValueError("genome_resources.organelle_chroms must list unique, non-empty names")
    selected = dict(resource)
    for key in paths:
        value = resource.get(key, "")
        if not isinstance(value, str) or has_forbidden_chars(value):
            raise ValueError(f"invalid genome_resources.{key} path")
        if value:
            try:
                selected[key] = str((native / value).resolve())
            except (OSError, RuntimeError, ValueError):
                raise ValueError(f"cannot resolve genome_resources.{key} path") from None
    return selected


def fold_keys(obj, label):
    if not isinstance(obj, dict):
        raise ValueError(f"{label} must be a JSON object")
    folded = {}
    for key, value in obj.items():
        lower = key.lower()
        if lower in folded:
            raise ValueError(f"duplicate case-insensitive key {key!r} in {label}")
        folded[lower] = value
    return folded


def valid_reference_path(rel):
    if not isinstance(rel, str) or not rel or is_placeholder(rel):
        return False
    if rel.startswith("/") or rel.endswith("/") or "\\" in rel or "\x00" in rel:
        return False
    parts = rel.split("/")
    return all(part and part not in (".", "..") for part in parts)


def native_paths(inventory, experiments):
    # Bind only the templates this Pack uses, not unrelated catalog metadata.
    if not inventory.is_file() or inventory.resolve() != inventory:
        raise ValueError(f"missing regular native entry {INVENTORY} in the approved checkout")
    wanted = dict.fromkeys(("cpm_bigwig", "macs3_peak", "qc_summary", "cuttag_fragment_size"), "sample")
    wanted.update(dict.fromkeys(experiments, "experiment"))
    doc = yaml.load(inventory.read_bytes(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    if not isinstance(doc, dict) or not isinstance(doc.get("artifacts"), list):
        raise ValueError("invalid native artifact inventory")
    paths = {}
    for item in doc["artifacts"]:
        role = item.get("id") if isinstance(item, dict) else None
        if not isinstance(role, str) or role not in wanted:
            continue
        scope = wanted[role]
        token = f"<{scope}>"
        template = item.get("path_template")
        if (role in paths or item.get("scope") != scope or not isinstance(template, str)
                or not template.startswith("results/") or token not in template):
            raise ValueError(f"invalid native artifact template for {role}")
        relative = template.removeprefix("results/").removesuffix("/")
        if not all(IDENT_RE.fullmatch(part) for part in relative.replace(token, "owner").split("/")):
            raise ValueError(f"invalid native artifact path for {role}")
        paths[role] = relative.replace(token, "{" + scope + "}")
    if missing := wanted.keys() - paths.keys():
        raise ValueError(f"missing native artifact templates: {sorted(missing)}")
    return paths


def validate_snakemake_profile(path, raw_doc=None):
    label = f"SiteProfile ({path})"
    doc = raw_doc if raw_doc is not None else load_json_object(path, "SiteProfile")
    fields = fold_keys(doc, label)
    unknown = sorted(set(fields) - SITE_PROFILE_KEYS)
    if unknown:
        raise ValueError(f"unknown fields in {label}: {', '.join(unknown)}")

    engine = fields.get("engine")
    if engine != "snakemake":
        raise ValueError(f"{label} must use Engine='snakemake', got {engine!r}")

    include_nf = fields.get("includenextflowconfig")
    if include_nf not in (None, False):
        raise ValueError(f"{label} cannot set IncludeNextflowConfig for Snakemake")
    nf_profile = fields.get("nextflowprofile")
    if nf_profile not in (None, ""):
        raise ValueError(f"{label} cannot set NextflowProfile for Snakemake")
    task_images = fields.get("taskimages")
    if task_images not in (None, {}):
        raise ValueError(f"{label} cannot set TaskImages for Snakemake")
    table_validator = fields.get("tablevalidator")
    if table_validator is not None and not isinstance(table_validator, dict):
        raise ValueError(f"{label} has invalid TableValidator")
    entry = fields.get("entry")
    if entry is not None and not isinstance(entry, str):
        raise ValueError(f"{label} has invalid Entry")

    missing = []
    version = fields.get("version")
    if (not isinstance(version, str) or not version.strip() or version != version.strip()
            or is_placeholder(version) or has_forbidden_chars(version)):
        missing.append("Version")

    endpoint = fields.get("endpoint")
    if not isinstance(endpoint, str) or is_placeholder(endpoint) or not RUNNER_ID_RE.fullmatch(endpoint):
        missing.append("Endpoint")

    profile_sha = fields.get("profile")
    if not isinstance(profile_sha, str) or not SHA256_RE.fullmatch(profile_sha):
        missing.append("Profile")

    program = fields.get("program")
    if (not isinstance(program, str) or not os.path.isabs(program)
            or is_placeholder(program) or has_forbidden_chars(program)):
        missing.append("Program")

    runtime = fields.get("runtime")
    if runtime not in ("local", "docker", "apptainer"):
        missing.append("Runtime")

    cfg_raw = fields.get("config")
    cgroup_parent, allow_subreaper, grace = "", False, 0
    if not isinstance(cfg_raw, dict):
        missing.append("Config")
    else:
        cfg = fold_keys(cfg_raw, f"{label}.Config")
        bad_cfg = sorted(set(cfg) - PROCTREE_CONFIG_KEYS)
        if bad_cfg:
            raise ValueError(f"unknown fields in {label}.Config: {', '.join(bad_cfg)}")
        cg = cfg.get("cgroupparent", "")
        al = cfg.get("allowsubreaper", False)
        gr = cfg.get("grace", 0)
        if (not isinstance(cg, str) or is_placeholder(cg) or has_forbidden_chars(cg)
                or (cg != "" and not os.path.isabs(cg))):
            missing.append("Config.CgroupParent")
        else:
            cgroup_parent = cg
        if not isinstance(al, bool):
            missing.append("Config.AllowSubreaper")
        else:
            allow_subreaper = al
        if isinstance(gr, bool) or not isinstance(gr, int) or gr < 0:
            missing.append("Config.Grace")
        else:
            grace = gr

    def optional_str(key, field_name):
        val = fields.get(key)
        if val is None:
            return ""
        if not isinstance(val, str):
            raise ValueError(f"{label} has non-string {field_name}")
        return val

    image = optional_str("image", "Image")
    image_sha = optional_str("imagesha", "ImageSHA")
    apptainer_path = optional_str("apptainerpath", "ApptainerPath")

    if runtime == "local":
        if image or image_sha or apptainer_path:
            raise ValueError(f"local Snakemake {label} must not set Image, ImageSHA or ApptainerPath")
    elif runtime == "docker":
        if apptainer_path:
            raise ValueError(f"docker Snakemake {label} must not set ApptainerPath")
        match = DOCKER_IMAGE_RE.fullmatch(image)
        if not match or is_placeholder(image):
            missing.append("Image")
        elif image_sha and image_sha != match.group(1):
            raise ValueError(f"{label} ImageSHA conflicts with pinned Docker Image digest")
    elif runtime == "apptainer":
        if not os.path.isabs(image) or is_placeholder(image) or has_forbidden_chars(image):
            missing.append("Image")
        if not SHA256_RE.fullmatch(image_sha):
            missing.append("ImageSHA")
        if apptainer_path and (
            not os.path.isabs(apptainer_path)
            or os.path.normpath(apptainer_path) != apptainer_path
            or os.path.basename(apptainer_path) != "apptainer"
            or is_placeholder(apptainer_path)
            or has_forbidden_chars(apptainer_path, (":", "\r", "\n", "\x00"))
        ):
            missing.append("ApptainerPath")

    if missing:
        raise ValueError(f"{label} missing or invalid required fields: {', '.join(missing)}")

    normalized = {
        "Engine": "snakemake",
        "Version": version,
        "Runtime": runtime,
        "Program": program,
        "Entry": "",
        "Endpoint": endpoint,
        "Profile": profile_sha,
        "Config": {
            "CgroupParent": cgroup_parent,
            "AllowSubreaper": allow_subreaper,
            "Grace": grace,
        },
    }
    if runtime == "docker":
        normalized["Image"] = image
        if image_sha:
            normalized["ImageSHA"] = image_sha
    elif runtime == "apptainer":
        normalized["Image"] = image
        normalized["ImageSHA"] = image_sha
        if apptainer_path:
            normalized["ApptainerPath"] = apptainer_path
    return normalized


def is_compatible_encode_reference(ref):
    fields = fold_keys(ref, "site reference")
    if fields.get("contract") != REFERENCE_CONTRACT:
        return False
    name = fields.get("name")
    version = fields.get("version")
    assembly = fields.get("assembly")
    closure = fields.get("closure_sha256")
    if (not isinstance(name, str) or not IDENT_RE.fullmatch(name) or is_placeholder(name)
            or not isinstance(version, str) or not IDENT_RE.fullmatch(version) or is_placeholder(version)
            or not isinstance(assembly, str) or not assembly.strip() or is_placeholder(assembly)):
        return False
    if not isinstance(closure, str) or not SHA256_RE.fullmatch(closure):
        return False
    members = fields.get("members")
    if not isinstance(members, list) or not members:
        return False
    slots = fields.get("slots")
    if not isinstance(slots, dict):
        return False
    if set(slots) != {"index"}:
        return False
    index_slot = slots["index"]
    if not isinstance(index_slot, dict):
        return False
    slot_fields = fold_keys(index_slot, "reference.slots.index")
    return (slot_fields.get("kind") == "prefix"
            and valid_reference_path(slot_fields.get("relative_path")))


def resolve_site_references(site_fields, site_path, requested):
    single = site_fields.get("reference")
    many = site_fields.get("references")
    if single is not None and many:
        raise ValueError(f"{site_path} cannot set both Reference and References")
    if single is not None:
        refs = [single]
    elif many is None:
        refs = []
    elif isinstance(many, list):
        refs = many
    else:
        raise ValueError(f"{site_path} has invalid References field")

    all_revs = {}
    compatible = []
    for ref in refs:
        if not isinstance(ref, dict):
            raise ValueError(f"{site_path} contains an invalid reference entry")
        ref_fields = fold_keys(ref, f"{site_path} reference")
        rev = ref_fields.get("version")
        if not isinstance(rev, str) or not IDENT_RE.fullmatch(rev) or is_placeholder(rev) or rev in all_revs:
            raise ValueError(f"{site_path} has missing, invalid or duplicate reference version")
        all_revs[rev] = ref
        if is_compatible_encode_reference(ref):
            compatible.append(rev)

    if requested is not None:
        if requested not in all_revs:
            raise ValueError(f"reference {requested!r} is not registered in {site_path}")
        if requested not in compatible:
            raise ValueError(
                f"site reference {requested!r} is not compatible with {REFERENCE_CONTRACT} (index prefix slot)"
            )
        return requested
    if len(compatible) == 1:
        return compatible[0]
    if not compatible:
        raise ValueError(f"no compatible {REFERENCE_CONTRACT} reference registered in {site_path}")
    raise ValueError(
        f"multiple compatible {REFERENCE_CONTRACT} references in {site_path}: "
        f"{', '.join(compatible)}; specify --reference"
    )


def inspect_site(site_path, target_version, requested_reference, explicit_profile):
    resolved_site = site_path.resolve(strict=True)
    site_fields = fold_keys(load_json_object(resolved_site, "site config"), str(resolved_site))
    reference = resolve_site_references(site_fields, resolved_site, requested_reference)

    protected_roots = []
    protected_files = {resolved_site}

    def add_root(value):
        if isinstance(value, str) and value and not is_placeholder(value):
            protected_roots.append(Path(value).resolve(strict=False))

    def add_file(value):
        if isinstance(value, str) and value and not is_placeholder(value):
            protected_files.add(Path(value).resolve(strict=False))

    for group_key in ("volumes", "scanroots"):
        group = site_fields.get(group_key)
        if group is not None and not isinstance(group, dict):
            raise ValueError(f"{resolved_site} has invalid {group_key}")
        if isinstance(group, dict):
            for path_val in group.values():
                add_root(path_val)

    readonly_packs = site_fields.get("readonlypacks")
    if readonly_packs is not None:
        if not isinstance(readonly_packs, list):
            raise ValueError(f"{resolved_site} has invalid ReadOnlyPacks")
        for item in readonly_packs:
            if not isinstance(item, dict):
                raise ValueError(f"{resolved_site} has invalid ReadOnlyPacks entry")
            add_root(fold_keys(item, "ReadOnlyPacks entry").get("packdir"))

    entries = []
    if any(k in site_fields for k in ("packdir", "packlocksha256", "siteprofile")):
        entries.append((False, site_fields))
    exec_packs = site_fields.get("executionpacks")
    if exec_packs is not None:
        if not isinstance(exec_packs, list):
            raise ValueError(f"{resolved_site} has invalid ExecutionPacks")
        for item in exec_packs:
            if not isinstance(item, dict):
                raise ValueError(f"{resolved_site} has invalid ExecutionPacks entry")
            folded = fold_keys(item, "ExecutionPacks entry")
            rec = folded.get("recoveryonly", False)
            if not isinstance(rec, bool):
                raise ValueError(f"{resolved_site} has invalid RecoveryOnly value")
            entries.append((rec, folded))

    active_encode_count = 0
    reused_profile = None
    for recovery_only, entry in entries:
        pack_dir = entry.get("packdir")
        pack_lock = entry.get("packlocksha256")
        profile_val = entry.get("siteprofile")
        for field_name, field_val in (
            ("PackDir", pack_dir),
            ("PackLockSHA256", pack_lock),
            ("SiteProfile", profile_val),
        ):
            if field_val is not None and not isinstance(field_val, str):
                raise ValueError(f"{resolved_site} has non-string {field_name}")
        add_root(pack_dir)
        add_file(profile_val)

        pack_id = pack_ver = None
        if is_placeholder(pack_lock):
            pack_lock = None
        if pack_dir and not is_placeholder(pack_dir):
            lock_path = Path(pack_dir) / "pack.lock.json"
            if not lock_path.is_file() or lock_path.is_symlink():
                raise ValueError(f"cannot read pack.lock.json in registered PackDir {pack_dir}")
            lock_doc = load_json_object(lock_path, "registered pack.lock.json", pack_lock)
            pack_id = lock_doc.get("id")
            pack_ver = lock_doc.get("version")
            if pack_id == "encode-chipseq":
                if not recovery_only:
                    active_encode_count += 1
                if pack_ver == target_version:
                    raise ValueError(
                        f"encode-chipseq version {target_version} is already registered in {resolved_site}; "
                        "pass a distinct --version for a replacement copy"
                    )

        if recovery_only or explicit_profile is not None:
            continue
        if not profile_val or is_placeholder(profile_val):
            if pack_id == "encode-chipseq":
                raise ValueError(f"active encode-chipseq entry in {resolved_site} has invalid SiteProfile path")
            continue
        if not os.path.isabs(profile_val):
            raise ValueError(f"active entry in {resolved_site} must use an absolute SiteProfile path")
        sp_path = Path(profile_val)
        raw_doc = load_json_object(sp_path, "site SiteProfile")
        if pack_id != "encode-chipseq" and fold_keys(raw_doc, "SiteProfile").get("engine") != "snakemake":
            continue
        if not pack_lock or not all(isinstance(v, str) and v for v in (pack_id, pack_ver)):
            raise ValueError("automatic Snakemake reuse requires a registered PackDir and PackLockSHA256")
        profile = validate_snakemake_profile(sp_path, raw_doc=raw_doc)
        if reused_profile is not None and profile != reused_profile:
            raise ValueError("multiple conflicting active Snakemake profiles; specify --profile explicitly")
        reused_profile = profile

    if active_encode_count > 1:
        raise ValueError(f"multiple active encode-chipseq entries in {resolved_site}")

    return reference, reused_profile, protected_roots, protected_files


def check_not_inside(path, forbidden_roots, label, allow_ancestor=True):
    for root in forbidden_roots:
        if path == root or root in path.parents or (not allow_ancestor and path in root.parents):
            raise ValueError(f"{label} must stay outside {root}")


def resolve_new_destination(raw_path, forbidden_roots):
    if raw_path.name in ("", ".", ".."):
        raise ValueError("destination must name a new directory")
    parent = raw_path.parent.resolve(strict=True)
    if not parent.is_dir():
        raise ValueError(f"destination parent is not a directory: {parent}")
    dest = parent / raw_path.name
    if has_forbidden_chars(str(dest), FORBIDDEN_ENTRY_CHARS):
        raise ValueError("destination path cannot contain commas, colons or newlines")
    if dest.exists() or dest.is_symlink():
        raise ValueError(f"destination already exists: {dest}")
    check_not_inside(dest, forbidden_roots, "destination", allow_ancestor=False)
    return dest


def resolve_new_file(raw_path, label, forbidden_roots, protected_files):
    if raw_path.name in ("", ".", ".."):
        raise ValueError(f"{label} must name a new file")
    parent = raw_path.parent.resolve(strict=True)
    if not parent.is_dir():
        raise ValueError(f"{label} parent is not a directory: {parent}")
    target = parent / raw_path.name
    if has_forbidden_chars(str(target)):
        raise ValueError(f"{label} path contains invalid characters")
    if target in protected_files or target.exists() or target.is_symlink():
        raise ValueError(f"{label} already exists and will not be overwritten: {target}")
    check_not_inside(target, forbidden_roots, label, allow_ancestor=True)
    return target


def write_exclusive_json(path, payload):
    data = (json.dumps(payload, indent=2) + "\n").encode("utf-8")
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(path, flags, 0o600)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
    except BaseException:
        try:
            path.unlink()
        except OSError:
            pass
        raise


def prepare(args):
    declaration = yaml.safe_load((PACK / "workflow.yaml").read_text())
    preview_version = declaration["version"]
    if not SEMVER_RE.fullmatch(args.version) or args.version == preview_version:
        raise ValueError(
            f"invalid --version {args.version!r}; must be SemVer distinct from preview {preview_version}"
        )

    if args.reference is not None and (not IDENT_RE.fullmatch(args.reference) or is_placeholder(args.reference)):
        raise ValueError(f"invalid --reference {args.reference!r}")
    if args.reference is None and args.site is None:
        raise ValueError("--reference is required unless --site uniquely selects a compatible reference")

    helixweave = args.helixweave.resolve(strict=True)
    native = args.native.resolve(strict=True)
    entries = {}
    for name in ("workflow/Snakefile", "scripts/make_manifest.py", "scripts/qc_common.py"):
        path = native / name
        if not path.is_file() or path.resolve() != path:
            raise ValueError(f"missing regular native entry {name} in the approved checkout")
        entries[name] = digest(path)

    protected_roots = [PACK.resolve(), native]
    protected_files = set()
    reused_profile = None

    if args.profile is not None:
        profile_src = args.profile.resolve(strict=True)
        protected_files.add(profile_src)
        reused_profile = validate_snakemake_profile(profile_src)

    if args.site is not None:
        reference, site_profile, site_roots, site_files = inspect_site(
            args.site, args.version, args.reference, args.profile
        )
        protected_roots.extend(site_roots)
        protected_files.update(site_files)
        if reused_profile is None:
            reused_profile = site_profile
    else:
        reference = args.reference

    tool_dirs = []
    for path in args.tool_dir:
        if not path.is_absolute() or not path.is_dir():
            raise ValueError("--tool-dir must be an absolute existing directory")
        path = path.resolve(strict=True)
        if has_forbidden_chars(str(path), (os.pathsep, "\r", "\n")):
            raise ValueError("invalid --tool-dir")
        check_not_inside(path, protected_roots, "--tool-dir")
        tool_dirs.append(str(path))
    protected_roots.extend(map(Path, tool_dirs))
    dest = resolve_new_destination(args.destination, protected_roots)
    profile_out = None
    entry_out = None
    if reused_profile is not None:
        file_roots = [*protected_roots, dest]
        profile_out = resolve_new_file(
            args.profile_out or (dest.parent / f"{dest.name}.profile.json"),
            "SiteProfile output",
            file_roots,
            protected_files,
        )
        if args.entry_out is not None:
            entry_out = resolve_new_file(
                args.entry_out,
                "ExecutionPacks entry output",
                file_roots,
                protected_files,
            )
            if entry_out == profile_out:
                raise ValueError("--entry-out and --profile-out must be distinct files")
    else:
        if args.profile_out is not None:
            raise ValueError("--profile-out requires a reusable Snakemake profile via --profile or --site")
        if args.entry_out is not None:
            raise ValueError("--entry-out requires a reusable Snakemake profile via --profile or --site")

    resource = selected_resources(args.config, reference, native)

    delivery = PACK / declaration["engine"]["entrypoint"]
    delivery_digest = digest(delivery)
    if delivery_digest != declaration["upstream"]["revision"]:
        raise ValueError("delivery entry differs from the preview declaration")
    results = yaml.safe_load((PACK / "site/results.yaml").read_text())
    experiments = {a["role"]: a["glob"] for a in results["artifacts"] if a["scope"] == "experiment"}
    declaration["outputs"]["artifacts"].extend(results["artifacts"])
    dictionary = json.loads((PACK / "dictionary.json").read_text())
    dictionary["formats"].update(results["formats"])
    binding = {
        "checkout": str(native),
        "entries": entries,
        "genome_resources": {reference: resource},
        "delivery": delivery_digest,
        "paths": native_paths(native / INVENTORY, experiments),
        "samples": {a["role"]: a["glob"] for a in results["artifacts"] if a["scope"] == "sample"},
        "experiments": experiments,
        "summary_columns": [c["name"] for c in results["formats"]["analysis_qc"]["columns"]],
    }
    if tool_dirs:
        binding["tool_dirs"] = tool_dirs
    created_dest = False
    created_files = []
    try:
        with tempfile.TemporaryDirectory(dir=dest.parent) as directory:
            stage = Path(directory)
            shutil.copytree(PACK / "upstream", stage / "upstream")
            (stage / "dictionary.json").write_text(json.dumps(dictionary, indent=2) + "\n")
            workflow = stage / "workflow"
            workflow.mkdir()
            shutil.copyfile(delivery, workflow / "delivery.smk")
            settings = workflow / "native.json"
            settings.write_text(json.dumps(binding, indent=2, sort_keys=True) + "\n")
            entry = workflow / "Snakefile"
            entry.write_text(
                f'BINDING_SHA256 = "{digest(settings)}"\n'
                + (PACK / "site/Snakefile").read_text()
            )
            declaration["version"] = args.version
            declaration["name"] = "ENCODE-style ChIP-seq / CUT&Tag (sample peaks, CPM, QC and ChIP-seq IDR)"
            declaration["upstream"]["revision"] = digest(entry)
            declaration["engine"]["runtime_profile"] = "encode-analysis"
            (stage / "workflow.yaml").write_text(yaml.safe_dump(declaration, sort_keys=False))
            subprocess.run(
                [helixweave, "pack", "compile", stage, "--write", "--json"],
                stdout=subprocess.DEVNULL,
                check=True,
            )
            preview = json.loads((PACK / "pack.lock.json").read_text())
            lock = json.loads((stage / "pack.lock.json").read_text())
            if lock["contract_sha256"] != preview["contract_sha256"]:
                raise ValueError("unexpected change to contract_sha256")
            if lock["result_contract_sha256"] != results["result_contract_sha256"]:
                raise ValueError("unexpected change to result_contract_sha256")
            shutil.copytree(stage, dest)  # Never overlay a previous installation.
            created_dest = True

        candidate = {
            "PackDir": str(dest),
            "PackLockSHA256": digest(dest / "pack.lock.json"),
            "SiteProfile": "<approved-snakemake-profile>",
            "ReferenceRevisions": [reference],
            "EngineParams": {"outdir": "results"},
        }
        if reused_profile is not None:
            bound_profile = dict(reused_profile, Entry=str(dest / "workflow/Snakefile"))
            write_exclusive_json(profile_out, bound_profile)
            created_files.append(profile_out)
            candidate["SiteProfile"] = str(profile_out)
            if entry_out is not None:
                write_exclusive_json(entry_out, candidate)
                created_files.append(entry_out)
    except BaseException:
        for path in created_files:
            try:
                path.unlink()
            except OSError:
                pass
        if created_dest:
            shutil.rmtree(dest, ignore_errors=True)
        raise

    if reused_profile is None:
        print("Missing: SiteProfile. Supply an approved Snakemake environment via --site or --profile.",
              file=sys.stderr)
    print(json.dumps(candidate, indent=2))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--helixweave", required=True, type=Path)
    parser.add_argument("--native", required=True, type=Path, help="approved 0.4.1 checkout")
    parser.add_argument("--config", required=True, type=Path, help="site genome_resources YAML")
    parser.add_argument("--tool-dir", type=Path, action="append", default=[],
                        help="approved native tool directory to prepend to PATH (repeat in order)")
    parser.add_argument(
        "--reference",
        help="approved reference version and genome key (optional if --site uniquely selects one)",
    )
    parser.add_argument(
        "--site",
        type=Path,
        help="existing HelixWeave site.json to inspect read-only for Snakemake profile and reference",
    )
    parser.add_argument(
        "--profile",
        type=Path,
        help="approved Snakemake SiteProfile JSON to reuse read-only for the new copy",
    )
    parser.add_argument(
        "--profile-out",
        type=Path,
        help="new file path for the copy-bound SiteProfile JSON (default: <destination>.profile.json)",
    )
    parser.add_argument(
        "--entry-out",
        type=Path,
        help="new file path for the ExecutionPacks entry JSON ready for pack add-execution / switch-execution",
    )
    parser.add_argument(
        "--version",
        default=DEFAULT_VERSION,
        help=f"SemVer version for the new Pack copy (default: {DEFAULT_VERSION})",
    )
    parser.add_argument("destination", type=Path, help="new private Pack directory")
    try:
        prepare(parser.parse_args())
    except (OSError, ValueError, subprocess.CalledProcessError, yaml.YAMLError) as error:
        parser.error(str(error))
