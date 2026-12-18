// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package mcpserver

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"sort"
	"strings"
	"time"
)

// errNoRepo is returned by the tools that need the repository.
var errNoRepo = errors.New("the kronspice repository root is not known: start the server inside the repository, or pass -repo DIR (or set KRONSPICE_REPO)")

// FindRepo returns the kronspice repository root at or above dir: the
// first directory with a go.mod declaring module
// github.com/fdamador/kronspice. It returns "" when there is none.
func FindRepo(dir string) string {
	dir, err := filepath.Abs(dir)
	if err != nil {
		return ""
	}
	for {
		if b, err := os.ReadFile(filepath.Join(dir, "go.mod")); err == nil {
			if moduleRe.Match(b) {
				return dir
			}
		}
		up := filepath.Dir(dir)
		if up == dir {
			return ""
		}
		dir = up
	}
}

var moduleRe = regexp.MustCompile(`(?m)^module\s+github\.com/fdamador/kronspice\s*$`)

// exampleInfo describes one example folder.
type exampleInfo struct {
	Name     string   `json:"name"`
	Summary  string   `json:"summary,omitempty"`
	Runnable bool     `json:"runnable"`          // has a Go main package
	Configs  []string `json:"configs,omitempty"` // evolve configs, repository-relative
}

// examples lists the example folders, sorted by name.
func (s *Server) examples() ([]exampleInfo, error) {
	if s.cfg.Repo == "" {
		return nil, errNoRepo
	}
	root := filepath.Join(s.cfg.Repo, "examples")
	ents, err := os.ReadDir(root)
	if err != nil {
		return nil, err
	}
	var list []exampleInfo
	for _, e := range ents {
		if !e.IsDir() || strings.HasPrefix(e.Name(), ".") {
			continue
		}
		dir := filepath.Join(root, e.Name())
		ex := exampleInfo{Name: e.Name(), Summary: readmeSummary(filepath.Join(dir, "README.md"))}
		files, _ := os.ReadDir(dir)
		for _, f := range files {
			n := f.Name()
			switch {
			case f.IsDir():
			case strings.HasSuffix(n, ".go") && !strings.HasSuffix(n, "_test.go") && !ex.Runnable:
				if b, err := os.ReadFile(filepath.Join(dir, n)); err == nil && mainRe.Match(b) {
					ex.Runnable = true
				}
			case strings.HasPrefix(n, "config") && strings.HasSuffix(n, ".json"):
				ex.Configs = append(ex.Configs, filepath.ToSlash(filepath.Join("examples", e.Name(), n)))
			}
		}
		if ex.Runnable || len(ex.Configs) > 0 {
			list = append(list, ex)
		}
	}
	sort.Slice(list, func(i, j int) bool { return list[i].Name < list[j].Name })
	return list, nil
}

var mainRe = regexp.MustCompile(`(?m)^package\s+main\b`)

// readmeSummary returns the first paragraph of prose in a README (after
// the title), cut to about 300 characters.
func readmeSummary(path string) string {
	b, err := os.ReadFile(path)
	if err != nil {
		return ""
	}
	var para []string
	for _, line := range strings.Split(string(b), "\n") {
		t := strings.TrimSpace(line)
		switch {
		case strings.HasPrefix(t, "#") || strings.HasPrefix(t, "![") || strings.HasPrefix(t, "```"):
			if len(para) > 0 {
				goto done
			}
		case t == "":
			if len(para) > 0 {
				goto done
			}
		default:
			para = append(para, t)
		}
	}
done:
	s := strings.Join(para, " ")
	if r := []rune(s); len(r) > 300 {
		s = string(r[:297]) + "…"
	}
	return s
}

func (s *Server) listExamples(_ context.Context, args json.RawMessage) (any, bool, error) {
	var a struct {
		Filter string `json:"filter"`
	}
	if err := decode(args, &a); err != nil {
		return nil, false, err
	}
	list, err := s.examples()
	if err != nil {
		return nil, false, err
	}
	f := strings.ToLower(strings.TrimSpace(a.Filter))
	out := []exampleInfo{}
	for _, e := range list {
		if f == "" || strings.Contains(strings.ToLower(e.Name), f) || strings.Contains(strings.ToLower(e.Summary), f) {
			out = append(out, e)
		}
	}
	return map[string]any{"repo": s.cfg.Repo, "examples": out}, false, nil
}

// runResult is kronspice_run_example's result.
type runResult struct {
	Name      string  `json:"name"`
	Command   string  `json:"command"`
	ExitCode  int     `json:"exit_code"`
	TimedOut  bool    `json:"timed_out,omitempty"`
	Seconds   float64 `json:"seconds"`
	Output    string  `json:"output"`
	Truncated bool    `json:"truncated,omitempty"`
}

func (s *Server) runExample(ctx context.Context, args json.RawMessage) (any, bool, error) {
	var a struct {
		Name           string   `json:"name"`
		Args           []string `json:"args"`
		TimeoutSec     float64  `json:"timeout_sec"`
		MaxOutputBytes int      `json:"max_output_bytes"`
	}
	if err := decode(args, &a); err != nil {
		return nil, false, err
	}
	list, err := s.examples()
	if err != nil {
		return nil, false, err
	}
	// The name must be one of the listed folders: no paths, no flags.
	var ex *exampleInfo
	for i := range list {
		if list[i].Name == a.Name {
			ex = &list[i]
		}
	}
	if ex == nil {
		return nil, false, fmt.Errorf("unknown example %q (see kronspice_list_examples)", a.Name)
	}
	if !ex.Runnable {
		return nil, false, fmt.Errorf("example %q has no Go program; run its config with kronspice_evolve (config_path %s)", a.Name, strings.Join(ex.Configs, " or "))
	}
	max := a.MaxOutputBytes
	if max <= 0 {
		max = 32 << 10
	}
	ctx, cancel := context.WithTimeout(ctx, timeout(a.TimeoutSec, 300, 3600))
	defer cancel()
	cmdArgs := append([]string{"run", "./examples/" + a.Name}, a.Args...)
	cmd := exec.CommandContext(ctx, s.cfg.GoCmd, cmdArgs...)
	cmd.Dir = s.cfg.Repo
	var buf bytes.Buffer
	cmd.Stdout, cmd.Stderr = &buf, &buf
	cmd.WaitDelay = 5 * time.Second
	start := time.Now()
	err = cmd.Run()
	res := runResult{Name: a.Name, Command: s.cfg.GoCmd + " " + strings.Join(cmdArgs, " "), Seconds: time.Since(start).Seconds()}
	if ctx.Err() == context.DeadlineExceeded {
		res.TimedOut = true
	}
	var ee *exec.ExitError
	switch {
	case err == nil:
	case errors.As(err, &ee):
		res.ExitCode = ee.ExitCode()
	default:
		res.ExitCode = -1
		buf.WriteString("\n" + err.Error())
	}
	out := buf.Bytes()
	if len(out) > max {
		out, res.Truncated = out[len(out)-max:], true
	}
	res.Output = strings.ToValidUTF8(string(out), "�")
	return res, res.ExitCode != 0 || res.TimedOut, nil
}
