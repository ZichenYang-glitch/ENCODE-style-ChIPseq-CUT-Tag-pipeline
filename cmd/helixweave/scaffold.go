package main

import (
	"bytes"
	"errors"
	"fmt"
	"os"
	"path/filepath"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func scaffoldCommand(args []string) (any, error) {
	if len(args) != 3 || args[1] != "--out" || args[0] == "" || args[2] == "" ||
		strings.HasPrefix(args[0], "-") || strings.HasPrefix(args[2], "-") {
		return nil, errors.New("helixweave pack scaffold SOURCE --out NEWDIR")
	}
	src, err := openReference(args[0])
	if err != nil {
		return nil, errors.New("请指定可读的本地上游目录 SOURCE")
	}
	defer func() { _ = src.Close() }()
	target, err := filepath.Abs(args[2])
	if err != nil {
		return nil, err
	}
	parent, err := openRoot(filepath.Dir(target), safefs.Work)
	if err != nil {
		return nil, errors.New("请在已有的可写父目录下指定 NEWDIR")
	}
	defer func() { _ = parent.Close() }()
	if src.Contains(parent) {
		return nil, errors.New("请在 SOURCE 之外新建草稿，保留上游原件")
	}

	name, params, err := scaffoldParams(src)
	if err != nil {
		return nil, err
	}
	result := map[string]any{
		"ok": true, "action": "scaffold", "written": true, "ready": false,
		"schema_source": name,
		"missing":       []string{"id", "version", "name", "upstream", "engine.entrypoint", "engine.runtime_profile", "engine.samplesheet", "outputs.artifacts"},
		"next":          "helixweave pack compile " + initCommand([]string{args[2]}),
	}
	path, origin := "upstream/params.json", "手动模板"
	hint := "未识别上游参数声明，请手填 upstream/params.json。"
	if name != "manual" {
		// Relative self-references may include the original file name.
		path = "upstream/" + name
		digest := pack.Digest(params)
		result["schema_sha256"] = digest
		origin = name + " SHA-256 " + digest
		hint = "已原样复制参数声明，未复制引用或开放参数。"
		if sheet := pack.HintSampleSheet(src, name, digest); sheet != nil {
			result["samplesheet_hint"] = sheet
			hint += "样本表提示仅供核对，请自行准备表定义和引用，按实际表头确认列序和映射。"
		} else {
			hint += "未取得明确的本地样本表列，请核对 input.schema 或手动填写。"
		}
	}
	result["upstream_params"] = path
	result["hint"] = hint + "请先补齐 workflow.yaml 和样本输入，核对参数、参考、主结果、生产进程、归属和必需 QC，再执行 next 预览。"

	// Create exclusively and publish the declaration last, just like site drafts.
	base := filepath.Base(target)
	if err := parent.Mkdir(base); err != nil {
		return nil, errors.New("无法新建 NEWDIR，已有文件或目录不会被覆盖")
	}
	if err := parent.Mkdir(filepath.Join(base, "upstream")); err != nil {
		return nil, err
	}
	for _, file := range []struct {
		path string
		data []byte
	}{
		{path, params},
		{"upstream/sample.json", []byte(scaffoldSchema)},
		{"dictionary.json", []byte(scaffoldDictionary)},
		{"workflow.yaml", fmt.Appendf(nil, scaffoldWorkflow, origin, path)},
	} {
		if err := parent.Write(filepath.Join(base, file.path), bytes.NewReader(file.data), false); err != nil {
			return nil, fmt.Errorf("草稿未写完，请另选新目录重试（%w）", err)
		}
	}
	return result, nil
}

// Reuse the native document intact, including grouped definitions, constraints
// and exact defaults. Hints never change the copied document or bind fields.
func scaffoldParams(src *safefs.Root) (string, []byte, error) {
	for _, name := range []string{"nextflow_schema.json", "params.schema.json", "params.json"} {
		data, err := pack.Read(src, name, pack.MaxCompiledFile)
		if errors.Is(err, os.ErrNotExist) {
			continue
		}
		if err != nil {
			return "", nil, fmt.Errorf("请检查 %s 是否为可读的普通文件且不超过 2 MiB", name)
		}
		value, err := pack.JSON(data)
		if err != nil {
			return "", nil, fmt.Errorf("%s 不是有效的参数声明 JSON（%w）", name, err)
		}
		doc, _ := value.(map[string]any)
		props, _ := doc["properties"].(map[string]any)
		groups, _ := doc["allOf"].([]any)
		// A params.json containing parameter values is not a schema.
		if (doc["type"] == nil || doc["type"] == "object") && (props != nil || len(groups) > 0) {
			return name, data, nil
		}
	}
	return "manual", []byte(scaffoldSchema), nil
}

const scaffoldSchema = `{
  "$schema": "https://json-schema.org/draft/2020-12/schema",
  "type": "object",
  "properties": {},
  "required": [],
  "additionalProperties": false
}
`

const scaffoldWorkflow = `# 作者草稿。请补齐空值，核对 Nextflow 文件交付模板和实际入口。
api_version: helixweave.io/v1
id: ""
version: ""
name: ""
qualification_tier: standard
upstream:
  name: ""
  release: ""
  revision: ""
  license: ""
engine:
  driver: nextflow
  entrypoint: ""
  runtime_profile: ""
  resume_capability: nextflow
  output_mode: files
  samplesheet:
    format: ""  # csv 或 tsv
    upstream_schema: upstream/sample.json
    expose_columns: []
    path_columns: []
schema:
  # 参数来源 %s
  upstream_params: %s
  # 确认后填写每组的 id、title、expose 和 defaults。上游默认值不会自动写入运行配置。
  sections: []
  locked_params: {}
reference: null
outputs:
  required_anchors: []
  artifacts:
    - role: ""
      process: ""
      glob: ""
      scope: ""  # run、sample 或 experiment，逐样本路径要含 {sample}
      cardinality: one
      format_profile: opaque
qc:
  dictionary: dictionary.json
  sources: []  # 如需结构化 QC，请同时填写词典 metrics。
`

const scaffoldDictionary = `{
  "version": "1.0",
  "formats": {
    "opaque": {
      "media_type": "application/octet-stream", "encoding": "identity",
      "entity_level": "owner", "unit": "bytes", "scaling": "none",
      "reader": "bytes", "visibility": "public", "columns": []
    }
  },
  "metrics": {}
}
`
