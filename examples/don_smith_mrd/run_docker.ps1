# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
#
# Runs the full don_smith_mrd study in Docker (Docker Desktop on Windows),
# detached, so it keeps running when this window closes. The search
# checkpoints every generation in examples/don_smith_mrd/ckpt; rerunning
# this script after an interruption continues where it stopped.
#
#   powershell -ExecutionPolicy Bypass -File examples/don_smith_mrd/run_docker.ps1
#   docker logs -f mrd                 # watch progress
#   docker stop mrd                    # stop (resume by running this again)
#
# Output: examples/don_smith_mrd/run_output.txt and viz/data/.
param([int]$Cpus = 0)
$ErrorActionPreference = 'Stop'
$root = Resolve-Path (Join-Path $PSScriptRoot '..\..')
docker rm -f mrd 2>$null | Out-Null
$dargs = @('run', '-d', '--name', 'mrd', '-v', "${root}:/src", '-w', '/src',
    '-v', 'kronspice-gomod:/go/pkg/mod', '-v', 'kronspice-gocache:/root/.cache/go-build')
if ($Cpus -gt 0) { $dargs += @('--cpus', "$Cpus") }
$dargs += @('golang:1.24-bookworm', 'sh', '-c',
    'go run ./examples/don_smith_mrd -data examples/don_smith_mrd/viz/data -ckpt examples/don_smith_mrd/ckpt 2>&1 | tee examples/don_smith_mrd/run_output.txt')
& docker @dargs
if ($LASTEXITCODE -ne 0) { throw "docker run failed (exit $LASTEXITCODE)" }
Write-Host "Started container 'mrd'. Follow it with: docker logs -f mrd"
