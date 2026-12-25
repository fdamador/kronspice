// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package mcpserver

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strings"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// evolveResult is kronspice_evolve's result.
type evolveResult struct {
	Name        string `json:"name"`
	Algorithm   string `json:"algorithm"`
	Generations int    `json:"generations"` // generations completed
	Evaluations int    `json:"evaluations"`
	Done        bool   `json:"done"`
	// Stopped is set when the run ended early: "timeout" (timeout_sec
	// reached, the best so far is reported) or "cancelled".
	Stopped string     `json:"stopped,omitempty"`
	Best    bestDesign `json:"best"`
	History []genRow   `json:"history"`
	Front   []frontRow `json:"front,omitempty"`
}

type bestDesign struct {
	Fitness       float64            `json:"fitness"`
	Values        map[string]float64 `json:"values,omitempty"` // gene label → value (value genomes)
	Parts         []partRow          `json:"parts,omitempty"`  // evolved parts (topology genomes)
	Programs      []string           `json:"programs,omitempty"`
	Objectives    []objectiveRow     `json:"objectives"`
	Failure       string             `json:"failure,omitempty"`
	Error         string             `json:"error,omitempty"`
	ModelSupplied float64            `json:"model_supplied_w"`
	Netlist       string             `json:"netlist,omitempty"`
}

type partRow struct {
	Name  string   `json:"name"`
	Kind  string   `json:"kind"`
	Nodes []string `json:"nodes"`
	Value float64  `json:"value"`
}

type objectiveRow struct {
	Name   string  `json:"name"`
	Error  float64 `json:"error"`
	Weight float64 `json:"weight"`
}

type genRow struct {
	Generation int     `json:"generation"`
	Best       float64 `json:"best"`
	Mean       float64 `json:"mean"`
	Failed     int     `json:"failed"`
	TimedOut   int     `json:"timed_out,omitempty"`
}

type frontRow struct {
	Errors []float64          `json:"errors"`
	Values map[string]float64 `json:"values,omitempty"`
}

// maxHistory is the most generation rows returned (evenly thinned).
const maxHistory = 100

func (s *Server) evolve(ctx context.Context, args json.RawMessage) (any, bool, error) {
	var a struct {
		Config      json.RawMessage `json:"config"`
		Netlist     string          `json:"netlist"`
		ConfigPath  string          `json:"config_path"`
		Generations int             `json:"generations"`
		Population  int             `json:"population"`
		Seed        *uint64         `json:"seed"`
		Workers     int             `json:"workers"`
		TimeoutSec  float64         `json:"timeout_sec"`
	}
	if err := decode(args, &a); err != nil {
		return nil, false, err
	}
	var raw []byte
	var src string
	switch {
	case len(a.Config) > 0 && a.ConfigPath != "":
		return nil, false, errors.New("give config (with netlist) or config_path, not both")
	case len(a.Config) > 0:
		if strings.TrimSpace(a.Netlist) == "" {
			return nil, false, errors.New("config needs netlist: the template or embryo netlist text")
		}
		raw, src = a.Config, a.Netlist
	case a.ConfigPath != "":
		p, err := s.repoPath(a.ConfigPath)
		if err != nil {
			return nil, false, err
		}
		if raw, err = os.ReadFile(p); err != nil {
			return nil, false, err
		}
		var probe struct {
			Netlist string `json:"netlist"`
		}
		if err := json.Unmarshal(raw, &probe); err != nil {
			return nil, false, fmt.Errorf("%s: %v", a.ConfigPath, err)
		}
		if probe.Netlist == "" {
			return nil, false, fmt.Errorf("%s: no netlist", a.ConfigPath)
		}
		np := probe.Netlist
		if !filepath.IsAbs(np) {
			np = filepath.Join(filepath.Dir(p), np)
		}
		if np, err = s.repoPath(np); err != nil {
			return nil, false, err
		}
		b, err := os.ReadFile(np)
		if err != nil {
			return nil, false, err
		}
		src = string(b)
	default:
		return nil, false, errors.New("give config (with netlist) or config_path")
	}
	var cfg evo.Config
	dec := json.NewDecoder(bytes.NewReader(raw))
	dec.DisallowUnknownFields()
	if err := dec.Decode(&cfg); err != nil {
		return nil, false, fmt.Errorf("%w: %v", evo.ErrBadConfig, err)
	}
	if a.Generations > 0 {
		cfg.GA.Generations = a.Generations
	}
	if a.Population > 0 {
		cfg.GA.Population = a.Population
	}
	if a.Seed != nil {
		cfg.GA.Seed = *a.Seed
	}
	ex, err := evo.NewExperiment(cfg, src)
	if err != nil {
		return nil, false, err
	}
	if a.Workers > 0 {
		ex.Options.Workers = a.Workers
	}
	rctx, cancel := context.WithTimeout(ctx, timeout(a.TimeoutSec, 300, 3600))
	defer cancel()
	st, err := evo.Run(rctx, ex.Problem, ex.Options, nil, nil)
	if st == nil {
		if err == nil {
			err = errors.New("evo: no state returned")
		}
		return nil, false, err
	}
	res := s.evolveSummary(ex, st)
	switch {
	case err == nil:
	case errors.Is(err, context.DeadlineExceeded):
		res.Stopped = "timeout"
	case errors.Is(err, context.Canceled):
		res.Stopped = "cancelled"
	default:
		return nil, false, err
	}
	return res, res.Best.Failure != "", nil
}

// repoPath resolves p against the repository root and refuses anything
// outside it, so a config cannot point the server at arbitrary files.
func (s *Server) repoPath(p string) (string, error) {
	if s.cfg.Repo == "" {
		return "", errNoRepo
	}
	if !filepath.IsAbs(p) {
		p = filepath.Join(s.cfg.Repo, p)
	}
	p = filepath.Clean(p)
	rel, err := filepath.Rel(s.cfg.Repo, p)
	if err != nil || rel == ".." || strings.HasPrefix(rel, ".."+string(filepath.Separator)) {
		return "", fmt.Errorf("%s is outside the repository", p)
	}
	return p, nil
}

func (s *Server) evolveSummary(ex *evo.Experiment, st *evo.State) evolveResult {
	labels := make([]string, len(ex.Problem.Space))
	for i, g := range ex.Problem.Space {
		labels[i] = g.Label()
	}
	values := func(v []float64) map[string]float64 {
		if len(v) == 0 || len(labels) == 0 {
			return nil
		}
		m := map[string]float64{}
		for i, x := range v {
			if i < len(labels) {
				m[labels[i]] = x
			}
		}
		return m
	}
	alg := map[evo.Algorithm]string{evo.NSGA2: "nsga2", evo.MAPElites: "map_elites"}[ex.Options.Algorithm]
	if alg == "" {
		alg = "weighted"
	}
	res := evolveResult{Name: ex.Config.Name, Algorithm: alg, Generations: st.Generation, Evaluations: st.Evaluations, Done: st.Done, History: []genRow{}}
	b := st.Best
	res.Best = bestDesign{Fitness: b.Fitness, Failure: b.Failure, Error: b.Error, ModelSupplied: b.ModelSupplied,
		Values: values(b.Values), Objectives: []objectiveRow{}}
	for i, ob := range ex.Problem.Objectives {
		if i < len(b.Terms) {
			res.Best.Objectives = append(res.Best.Objectives, objectiveRow{Name: ob.Name, Error: b.Terms[i], Weight: ob.Weight})
		}
	}
	if c, _, err := ex.Problem.Circuit(b.Genome); err == nil {
		if ex.Problem.Topology != nil {
			for _, p := range b.Genome.Program {
				res.Best.Programs = append(res.Best.Programs, evo.FormatProgram(p))
			}
			for _, e := range c.Elements[len(ex.Problem.Template.Elements):] {
				pr := partRow{Name: e.Name, Kind: string(rune(e.Kind)), Value: e.Value}
				switch e.Kind {
				case circuit.BJT, circuit.Diode:
					pr.Value = e.Area
				case circuit.MOSFET:
					pr.Value = e.Params["w"]
				}
				for _, n := range e.Nodes {
					pr.Nodes = append(pr.Nodes, c.NodeNames[n])
				}
				for _, n := range e.Extra {
					pr.Nodes = append(pr.Nodes, c.NodeNames[n])
				}
				res.Best.Parts = append(res.Best.Parts, pr)
			}
		}
		title := fmt.Sprintf("%s: best, fitness %g", ex.Config.Name, b.Fitness)
		if b.ModelSupplied > 0 {
			title += fmt.Sprintf(", model-supplied %g W", b.ModelSupplied)
		}
		c.Title = title
		var nb bytes.Buffer
		if c.WriteNetlist(&nb, ex.Control...) == nil {
			res.Best.Netlist = nb.String()
		}
	}
	idx := picks(len(st.History), maxHistory)
	for k := range st.History {
		if idx != nil && !contains(idx, k) {
			continue
		}
		h := st.History[k]
		res.History = append(res.History, genRow{Generation: h.Generation, Best: finite(h.Best), Mean: finite(h.Mean), Failed: h.Failed, TimedOut: h.TimedOut})
	}
	if ex.Options.Algorithm == evo.NSGA2 {
		front := append([]evo.Individual(nil), st.Front...)
		sort.SliceStable(front, func(i, j int) bool { return front[i].Terms[0] < front[j].Terms[0] })
		for _, ind := range front {
			res.Front = append(res.Front, frontRow{Errors: ind.Terms, Values: values(ind.Values)})
		}
	}
	return res
}

func contains(idx []int, k int) bool {
	i := sort.SearchInts(idx, k)
	return i < len(idx) && idx[i] == k
}

// finite maps ±Inf and NaN (an all-failed generation's mean) to the
// largest float, since JSON has no infinities.
func finite(x float64) float64 {
	if math.IsNaN(x) || math.IsInf(x, 0) {
		return math.MaxFloat64
	}
	return x
}
