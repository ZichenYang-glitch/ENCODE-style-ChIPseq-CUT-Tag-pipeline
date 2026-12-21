package main

import (
	"bytes"
	"encoding/json"
	"errors"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// Keep the packaged template path and its working directory for plain init.
func initSite(args []string, machine bool) (any, error) {
	for _, arg := range args {
		key, _, _ := strings.Cut(arg, "=")
		if key == "--pack" || key == "--config" || key == "--approval" || key == "--local-admin" {
			return preparePack(args, machine, false)
		}
	}
	exe, err := os.Executable()
	if err != nil {
		return nil, err
	}
	mode := []string{"--init"}
	if machine {
		mode = append(mode, "--json")
	}
	cmd := exec.Command(filepath.Join(filepath.Dir(exe), "start-site"), append(mode, args...)...)
	var input bytes.Buffer
	if err := json.NewEncoder(&input).Encode(initTools()); err != nil {
		return nil, err
	}
	cmd.Stdin = &input
	raw, err := cmd.Output()
	if err != nil {
		if len(args) == 1 && (args[0] == "--help" || args[0] == "-h") {
			return helpOutput(initPackUsage, machine)
		}
		var exit *exec.ExitError
		if errors.As(err, &exit) && len(exit.Stderr) != 0 {
			return nil, errors.New(strings.TrimSpace(string(exit.Stderr)))
		}
		return nil, errors.New("请解压同版完整 Linux 包，确认 start-site 可执行且已安装系统 Python 3，再运行 helixweave init")
	}
	if (slices.Contains(args, "--help") || slices.Contains(args, "-h")) && !json.Valid(raw) {
		return helpOutput(string(raw)+"\n核对候选版本或为新站安装工作流\n"+initPackUsage, machine)
	}
	if machine {
		return json.RawMessage(raw), nil
	}
	return string(raw), nil
}

// The service uses its own search path. Only propose a private override
// if the default is absent and the runner accepts this installation.
func initTools() map[string]any {
	detected := map[string]string{}
	for _, name := range []string{"docker", "apptainer"} {
		// Relative PATH matches count for discovery. The runner still requires an absolute override.
		if path, err := exec.LookPath(name); err == nil || errors.Is(err, exec.ErrDot) {
			detected[name] = path
		}
	}
	site := runner.Site{Engine: "nextflow", Runtime: "apptainer"}
	apptainer := site.ApptainerReady()
	if !apptainer && detected["apptainer"] != "" {
		site.ApptainerPath = detected["apptainer"]
		if site.CheckApptainerPath() != nil {
			site.ApptainerPath = ""
		}
	}
	return map[string]any{
		"detected": detected,
		"service_executable": map[string]bool{
			"docker":    (runner.Site{Program: runner.DockerProgram}).HostProgramReady(),
			"apptainer": apptainer,
		},
		"apptainer_path": site.ApptainerPath,
	}
}
