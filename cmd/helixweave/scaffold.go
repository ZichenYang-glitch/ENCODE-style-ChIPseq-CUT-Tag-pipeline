package main

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"strings"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const workflowHelp = `HelixWeave · 接入本地工作流

已有执行包      helixweave pack install PACK --config site.json
已有站点模板    helixweave init NEW_SITE --pack PACK --config site.json
在安装命令后加 --json 只读预览。保存新配置后，排空任务再切换服务。

从单个脚本生成包并接入已有站点
  helixweave pack scaffold report.py --out my-report
  helixweave pack install my-report --profile local.json --config site.json
新站可将第二条换成 helixweave init NEW_SITE --pack my-report --profile local.json
local.json 示例（按本机路径和版本修改）
  {"Engine":"custom","Runtime":"local","Program":"/usr/bin/python3","Version":"3.12"}
Snakefile 或 .smk 使用 snakemake 引擎及对应程序。默认读取 plan/samples.tsv 和
plan/params.json，交付 results/result.txt。源码目录只生成待补全的作者草稿。
更多示例见随包 SITE.md 和 helixweave pack install --help。
`

func scaffoldCommand(args []string) (any, error) {
	if len(args) != 3 || args[1] != "--out" || args[0] == "" || args[2] == "" ||
		strings.HasPrefix(args[0], "-") || strings.HasPrefix(args[2], "-") {
		return nil, errors.New("helixweave pack scaffold SOURCE --out NEWDIR")
	}
	target, err := filepath.Abs(args[2])
	if err != nil {
		return nil, err
	}
	parent, err := openRoot(filepath.Dir(target), safefs.Work)
	if err != nil {
		return nil, errors.New("请在已有的可写父目录下指定 NEWDIR")
	}
	defer func() { _ = parent.Close() }()
	src, err := openReference(args[0])
	if errors.Is(err, syscall.ENOTDIR) {
		return scaffoldScript(args[0], args[2], target, parent)
	}
	if err != nil {
		return nil, errors.New("请指定可读的本地上游目录或单个 .py、Snakefile、.smk 普通文件")
	}
	defer func() { _ = src.Close() }()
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

	if err := writeScaffold(parent, target, false, []scaffoldFile{
		{path, params},
		{"upstream/sample.json", []byte(scaffoldSchema)},
		{"dictionary.json", []byte(scaffoldDictionary)},
		{"workflow.yaml", fmt.Appendf(nil, scaffoldWorkflow, origin, path)},
	}); err != nil {
		return nil, err
	}
	return result, nil
}

var scaffoldID = regexp.MustCompile(`^[a-z][a-z0-9-]{0,63}$`)

func scaffoldScript(source, out, target string, parent *safefs.Root) (any, error) {
	id := filepath.Base(target)
	if !scaffoldID.MatchString(id) {
		return nil, errors.New("NEWDIR 末级目录名用作 Pack ID，须以小写字母开头，仅含小写字母、数字和连字符，最多 64 字符")
	}
	dir, name := filepath.Split(source)
	var driver, entry string
	switch {
	case filepath.Ext(name) == ".py":
		driver, entry = "custom", "upstream/main.py"
	case name == "Snakefile" || filepath.Ext(name) == ".smk":
		driver, entry = "snakemake", "upstream/Snakefile"
	default:
		return nil, errors.New("单文件入口仅支持 .py、Snakefile 或 .smk")
	}
	data, err := readScaffoldScript(dir, name)
	if err != nil {
		return nil, err
	}
	if err := writeScaffold(parent, target, true, []scaffoldFile{
		{entry, data},
		{"upstream/params.json", []byte(scaffoldSchema)},
		{"upstream/sample.json", []byte(scaffoldSample)},
		{"dictionary.json", []byte(scaffoldDictionary)},
		{"workflow.yaml", fmt.Appendf(nil, scaffoldScriptWorkflow, id, pack.Digest(data), driver, entry)},
	}); err != nil {
		return nil, err
	}
	return map[string]any{
		"ok": true, "action": "scaffold", "written": true, "ready": false,
		"pack_id": id, "driver": driver, "entrypoint": entry,
		"hint": "已编译，未运行脚本或复制依赖。请确认脚本从运行目录读取 plan/samples.tsv（仅 sample 列）和 plan/params.json，写出 results/result.txt。约定不符时请修改 workflow.yaml 并重新编译，或提供适配脚本。生成成功不代表可运行。",
		"next": "helixweave pack install " + initCommand([]string{out}) + " --profile local.json",
	}, nil
}

func readScaffoldScript(dir, name string) ([]byte, error) {
	src, err := openReference(dir)
	if err != nil {
		return nil, err
	}
	defer func() { _ = src.Close() }()
	file, err := src.Read(name)
	if err != nil {
		return nil, errors.New("请指定可读的普通文件，不支持链接")
	}
	defer func() { _ = file.Close() }()
	info, err := file.Stat()
	if err != nil || info.Sys().(*syscall.Stat_t).Nlink != 1 {
		return nil, errors.New("请指定独立的普通文件，不支持硬链接")
	}
	const limit = 32 << 20 // Same entry budget as CheckEntryDigest.
	data, err := io.ReadAll(io.LimitReader(file, limit+1))
	if err != nil || len(data) > limit {
		return nil, errors.New("请检查入口文件是否可读且不超过 32 MiB")
	}
	return data, nil
}

type scaffoldFile struct {
	path string
	data []byte
}

// Create exclusively and publish the declaration last, just like site drafts.
func writeScaffold(parent *safefs.Root, target string, compile bool, files []scaffoldFile) error {
	if err := parent.Mkdir(filepath.Base(target)); err != nil {
		return errors.New("无法新建 NEWDIR，已有文件或目录不会被覆盖")
	}
	root, err := openRoot(target, safefs.Work)
	if err != nil {
		return err
	}
	defer func() { _ = root.Close() }()
	if err := root.Mkdir("upstream"); err != nil {
		return err
	}
	for _, file := range files {
		if err := root.Write(file.path, bytes.NewReader(file.data), false); err != nil {
			return fmt.Errorf("草稿未写完，请另选新目录重试（%w）", err)
		}
	}
	if compile {
		_, err = pack.CompileForAuthor(root, true, bundle.CheckContract)
	}
	return err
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

const scaffoldSample = `{
  "$schema": "https://json-schema.org/draft/2020-12/schema",
  "type": "object",
  "properties": {"sample": {"type": "string"}},
  "required": ["sample"],
  "additionalProperties": false
}
`

const scaffoldScriptWorkflow = `# 请核对入口在运行目录读取的 plan/samples.tsv、plan/params.json 和写出的 results/result.txt。
api_version: helixweave.io/v1
id: %[1]q
version: "0.1.0"
name: %[1]q
qualification_tier: standard
upstream:
  name: %[1]q
  release: "0.1.0"
  revision: %[2]q
  license: NOASSERTION
engine:
  driver: %[3]s
  entrypoint: %[4]s
  runtime_profile: local
  resume_capability: none
  output_mode: files
  samplesheet:
    format: tsv
    upstream_schema: upstream/sample.json
    expose_columns: [sample]
    path_columns: []
schema:
  upstream_params: upstream/params.json
  sections: []
  locked_params: {}
reference: null
outputs:
  required_anchors: []
  artifacts:
    - role: result
      glob: result.txt  # 相对 results/
      scope: run
      cardinality: one
      format_profile: opaque
qc:
  dictionary: dictionary.json
  sources: []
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
