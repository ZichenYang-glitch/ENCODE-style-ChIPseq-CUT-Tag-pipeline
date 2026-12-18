package main

import (
	"fmt"
	"io"
	"strings"
)

func (r siteDraft) confirmInstall(tty io.ReadWriter, digest, detail string) bool {
	action := "只保存新配置，保留原配置"
	if r.Action == "unchanged" {
		action = "仅补回原镜像，不改配置，无需重启"
	} else if r.hasGaps() {
		action = "下载缺少的镜像并保存新配置，保留原配置"
	}
	prompt := fmt.Sprintf("%s预览摘要 %s\n%s已对照独立可信发布记录核对来源、版本、锁及配置，确认%s？[y/N]", r.installText(), digest, detail, action)
	return strings.EqualFold(terminalLine(tty, prompt), "y")
}
