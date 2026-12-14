import json
import shlex
from pathlib import Path


def normalize_vep_annotation_config(annotation_config, tools_config):
    if not isinstance(annotation_config, dict):
        return annotation_config

    vep_cfg = annotation_config.get("vep_annotation", {})
    if not isinstance(vep_cfg, dict):
        return annotation_config

    tool_name = vep_cfg.get("tool") or "VEP v.95"
    tool_cfg = vep_cfg.get(tool_name, {})
    if not isinstance(tool_cfg, dict):
        return annotation_config

    legacy_args = tool_cfg.get("args", vep_cfg.get("args", []))
    runtime_tool = tools_config.get(tool_name, {})
    runtime_tool = runtime_tool if isinstance(runtime_tool, dict) else {}
    containerized = bool(runtime_tool.get("container") or runtime_tool.get("image"))
    resolved = build_vep_args(legacy_args, tools_config, containerized=containerized)
    tool_cfg["resolved_args"] = shell_join(resolved)
    vep_cfg[tool_name] = tool_cfg
    annotation_config["vep_annotation"] = vep_cfg
    return annotation_config


def build_vep_args(legacy_args, tools_config, containerized=False):
    if isinstance(legacy_args, list):
        return filter_supported_vep_args(normalize_vep_arg_list(legacy_args))
    if not isinstance(legacy_args, dict):
        return []

    args = []
    args.extend(as_list(legacy_args.get("args")))
    args.extend(as_list(legacy_args.get("features")))
    args.extend(as_list(legacy_args.get("af")))

    assembly = legacy_args.get("assembly") or "GRCh37"
    species = legacy_args.get("species") or "homo_sapiens"
    if assembly:
        args.extend(["--assembly", assembly])
    if species:
        args.extend(["--species", species])

    args.extend(plugin_args(legacy_args.get("plugins", {}), tools_config, containerized=containerized))
    return filter_supported_vep_args([str(item) for item in args if str(item)])


def normalize_vep_arg_list(values):
    items = [str(item).strip() for item in values if str(item).strip()]
    if items and items[0] == "{" and items[-1] == "}":
        try:
            payload = json.loads("\n".join(items))
        except (TypeError, ValueError):
            payload = None
        if isinstance(payload, dict) and isinstance(payload.get("args"), list):
            items = [str(item).strip() for item in payload["args"] if str(item).strip()]

    normalized = []
    for item in items:
        if item.startswith("--") and any(character.isspace() for character in item):
            try:
                normalized.extend(shlex.split(item))
            except ValueError:
                normalized.append(item)
        else:
            normalized.append(item)
    return normalized


def filter_supported_vep_args(args):
    unsupported_flags = {"--af_esp"}
    filtered = []
    skip_next = False
    for arg in args:
        if skip_next:
            skip_next = False
            continue
        if arg in unsupported_flags:
            continue
        filtered.append(arg)
    return filtered


def plugin_args(plugins, tools_config, containerized=False):
    if not isinstance(plugins, dict):
        return []

    args = []
    for plugin in as_list(plugins.get("list")):
        plugin_cfg = plugins.get(plugin, {})
        if not isinstance(plugin_cfg, dict):
            plugin_cfg = {}
        tool_cfg = tools_config.get(plugin, {})
        if not isinstance(tool_cfg, dict):
            tool_cfg = {}

        path = tool_cfg.get("container_path") if containerized else tool_cfg.get("local_path")
        path = path or tool_cfg.get("path", "")
        files = plugin_cfg.get("files", "")
        if not files:
            files = tool_cfg.get("container_files") if containerized else tool_cfg.get("local_files")
            files = files or tool_cfg.get("files", "")
        fields = plugin_cfg.get("fields", "")
        if plugin == "SpliceAI":
            parts = [plugin]
            for option in as_list(files):
                option = str(option)
                key, separator, value = option.partition("=")
                if key in ("snv", "indel") and separator and value:
                    option = f"{key}={Path(path or '') / value}"
                parts.append(option)
            parts.extend(str(value) for value in as_list(fields))
        else:
            parts = [plugin, *(str(value) for value in (path, files, fields) if value)]
        args.extend(["--plugin", ",".join(parts)])
    return args


def as_list(value):
    if value in (None, ""):
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, str):
        if "," in value:
            return [item.strip() for item in value.split(",") if item.strip()]
        return [value]
    return [value]


def shell_join(args):
    return " ".join(shlex.quote(str(item)) for item in args if str(item))
