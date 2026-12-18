// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command kronspice-mcp is the kronspice MCP server: it lets AI assistants
// (Claude Code, Claude Desktop and other MCP clients) simulate netlists,
// run the examples, evolve circuits and export KiCad schematics through the
// Model Context Protocol on standard input and output.
//
//	kronspice-mcp [-repo DIR]
//
// The repository root (for the example tools and evolve config paths) is
// -repo, else $KRONSPICE_REPO, else found by walking up from the working
// directory. Setup for each client: doc/mcp.md.
package main

import (
	"context"
	"flag"
	"fmt"
	"os"
	"os/signal"
	"path/filepath"

	"github.com/fdamador/kronspice/mcpserver"
)

// version is set at release build time (-ldflags "-X main.version=v1.2.3").
var version = "dev"

func main() {
	repo := flag.String("repo", "", "kronspice repository root (default: $KRONSPICE_REPO, or found above the working directory)")
	goCmd := flag.String("go", "go", "go command used to run examples")
	showVersion := flag.Bool("version", false, "print the version and exit")
	flag.Parse()
	if *showVersion {
		fmt.Println("kronspice-mcp", version)
		return
	}
	root := *repo
	if root == "" {
		root = os.Getenv("KRONSPICE_REPO")
	}
	if root == "" {
		if wd, err := os.Getwd(); err == nil {
			root = mcpserver.FindRepo(wd)
		}
	}
	if root != "" {
		abs, err := filepath.Abs(root)
		if err != nil {
			fmt.Fprintln(os.Stderr, "kronspice-mcp:", err)
			os.Exit(2)
		}
		root = abs
		fmt.Fprintln(os.Stderr, "kronspice-mcp: repository", root)
	} else {
		fmt.Fprintln(os.Stderr, "kronspice-mcp: repository not found; example tools disabled (use -repo)")
	}
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt)
	defer stop()
	srv := mcpserver.New(mcpserver.Config{Repo: root, Version: version, GoCmd: *goCmd})
	if err := srv.Serve(ctx, os.Stdin, os.Stdout); err != nil {
		fmt.Fprintln(os.Stderr, "kronspice-mcp:", err)
		os.Exit(1)
	}
}
