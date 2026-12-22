package pack

import (
	"maps"
	"reflect"
	"testing"
)

func TestGroupFiles(t *testing.T) {
	file := func(ref, name string) scanFile {
		return scanFile{ref, ScanBinding{Root: "input", Path: name, Size: 7, Stamp: "stamp-" + ref, Modified: 123}}
	}
	bound := func(f scanFile, sample, column string) ScanBinding {
		b := f.binding
		b.Owner, b.Column = sample, column
		return b
	}
	add := func(cells map[string]string) object {
		return object{"operation": "add", "row_id": nil, "cells": cells}
	}
	issue := func(code, path, hint string) object {
		v := object{"code": code, "message": code, "severity": "error", "path": path}
		if hint != "" {
			v["hint"] = hint
		}
		return v
	}
	check := func(t *testing.T, entries, issues []object, bindings map[string]ScanBinding, wantEntries, wantIssues []object, wantBindings map[string]ScanBinding) {
		t.Helper()
		if !reflect.DeepEqual(entries, wantEntries) || !reflect.DeepEqual(issues, wantIssues) || !maps.Equal(bindings, wantBindings) {
			t.Fatalf("got %v %v %+v, want %v %v %+v", entries, issues, bindings, wantEntries, wantIssues, wantBindings)
		}
	}

	schema, err := compileSchema(object{"type": "string", "pattern": `\.tsv(\.gz)?$`})
	if err != nil {
		t.Fatal(err)
	}
	generic := &AST{}
	generic.decl.Engine.Sheet.Paths = []string{"input_file"}
	reads := &AST{cells: object{"sample_id": object{}, "layout": object{}}}
	reads.decl.Engine.Sheet.Paths = []string{"fastq_1", "fastq_2"}
	notes := file("skip", "notes.txt")

	t.Run("single files and column filter", func(t *testing.T) {
		z, a := file("f1", "z_R1.tsv.gz"), file("f2", "sub/a.tsv")
		entries, issues, bindings := generic.groupFiles([]scanFile{notes, z, a}, schema)
		check(t, entries, issues, bindings, []object{
			add(map[string]string{"sample": "a", "input_file": "f2"}),
			add(map[string]string{"sample": "z_R1", "input_file": "f1"}),
		}, []object{}, map[string]ScanBinding{"f1": bound(z, "z_R1", "input_file"), "f2": bound(a, "a", "input_file")})
	})
	t.Run("ambiguous files lose their binding", func(t *testing.T) {
		entries, issues, bindings := generic.groupFiles([]scanFile{
			file("x", "z.tsv"), file("y", "a/z.tsv.gz"), file("bad", "bad!.tsv"), file("w", "b/z.tsv"),
		}, schema)
		check(t, entries, issues, bindings, []object{}, []object{
			issue("AMBIGUOUS_SAMPLE_FILE", "a/z.tsv.gz", "z.tsv"),
			issue("INVALID_SAMPLE_ID", "bad!.tsv", ""),
			issue("AMBIGUOUS_SAMPLE_FILE", "b/z.tsv", ""),
		}, map[string]ScanBinding{})
	})
	t.Run("cross-directory pair and optional second column", func(t *testing.T) {
		a := *reads
		a.optional = []string{"fastq_2"}
		z2, z1, b := file("r2", "x/z_R2.fq"), file("r1", "y/z_R1_001.fastq.gz"), file("one", "y/b.1.fq")
		entries, issues, bindings := a.groupFiles([]scanFile{z2, notes, z1, b}, nil)
		check(t, entries, issues, bindings, []object{
			add(map[string]string{"sample_id": "b", "fastq_1": "one", "fastq_2": "", "layout": "SE"}),
			add(map[string]string{"sample_id": "z", "fastq_1": "r1", "fastq_2": "r2", "layout": "PE"}),
		}, []object{}, map[string]ScanBinding{
			"r1": bound(z1, "z", "fastq_1"), "r2": bound(z2, "z", "fastq_2"), "one": bound(b, "b", "fastq_1"),
		})
	})
	t.Run("duplicates precede sorted missing mates", func(t *testing.T) {
		z, a := file("z", "z_1.fq"), file("a", "a_2.fq")
		x, y, b := file("x", "b_1.fq"), file("y", "sub/b_R1.fq"), file("b", "b_2.fq")
		entries, issues, bindings := reads.groupFiles([]scanFile{z, x, y, file("bad", "bad!_1.fq"), a, b}, nil)
		check(t, entries, issues, bindings, []object{
			add(map[string]string{"sample_id": "b", "fastq_1": "y", "fastq_2": "b", "layout": "PE"}),
		}, []object{
			issue("AMBIGUOUS_READ_PAIR", "sub/b_R1.fq", "b_1.fq"),
			issue("INVALID_SAMPLE_ID", "bad!_1.fq", ""),
			issue("INCOMPLETE_READ_PAIR", "a", ""),
			issue("INCOMPLETE_READ_PAIR", "z", ""),
		}, map[string]ScanBinding{
			"x": bound(x, "b", "fastq_1"), "y": bound(y, "b", "fastq_1"), "b": bound(b, "b", "fastq_2"),
			"z": bound(z, "z", "fastq_1"), "a": bound(a, "a", "fastq_2"),
		})
	})
	t.Run("no matching files", func(t *testing.T) {
		entries, issues, bindings := generic.groupFiles([]scanFile{notes}, schema)
		check(t, entries, issues, bindings, []object{}, []object{issue("NO_COMPATIBLE_FILES", "samples", "")}, map[string]ScanBinding{})
		entries, issues, bindings = reads.groupFiles([]scanFile{notes}, nil)
		check(t, entries, issues, bindings, []object{}, []object{issue("NO_COMPATIBLE_READS", "samples", "")}, map[string]ScanBinding{})
	})
}
