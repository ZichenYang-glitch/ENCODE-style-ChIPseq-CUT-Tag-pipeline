package main

import (
	"fmt"
	"io"
	"strings"
)

func (r siteDraft) confirmInstall(tty io.ReadWriter, digest, detail string) bool {
	action := "保存新配置，保留原配置"
	if r.Managed && r.Action != "draft" {
		action = "保存到上述固定配置"
	}
	if r.Action == "unchanged" {
		action = "仅补回原镜像，不改配置"
	} else if r.hasGaps() {
		action = "下载缺少的镜像并" + action
	}
	prompt := fmt.Sprintf("%s预览摘要 %s\n%s确认信任此来源并%s？[y/N]", r.installText(), digest, detail, action)
	return strings.EqualFold(terminalLine(tty, prompt), "y")
}
