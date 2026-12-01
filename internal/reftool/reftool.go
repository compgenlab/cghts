// Package reftool finds the reference implementations tests compare cghts
// against -- samtools, bgzip, tabix, bcftools, an htscodecs decoder.
//
// A test whose reference tool is missing skips, so a run without htslib
// installed still passes. That is also the danger: if CI lost a tool, every
// comparison against it would skip and the build would stay green, checking
// nothing. With CGHTS_REQUIRE_REFERENCE_TOOLS set, as CI sets it, a missing
// tool fails the test instead.
package reftool

import (
	"os"
	"os/exec"
	"testing"
)

// Required reports whether a missing reference tool is a failure.
func Required() bool { return os.Getenv("CGHTS_REQUIRE_REFERENCE_TOOLS") != "" }

// Require returns the path of the named tool. Without it the test skips, or
// fails when CGHTS_REQUIRE_REFERENCE_TOOLS is set.
func Require(t testing.TB, name string) string {
	t.Helper()
	p, err := exec.LookPath(name)
	if err != nil {
		missing(t, name)
		t.Skipf("%s not on PATH; it is the reference this test compares against", name)
	}
	return p
}

// Find is Require for a check that is one part of a larger test: without the
// tool it reports false and the test carries on, unless the tool is required.
func Find(t testing.TB, name string) (string, bool) {
	t.Helper()
	p, err := exec.LookPath(name)
	if err != nil {
		missing(t, name)
		t.Logf("%s not on PATH; this comparison was not run", name)
		return "", false
	}
	return p, true
}

// Env is Require for a tool named by an environment variable (a decoder
// built for the test, say) rather than found on PATH.
func Env(t testing.TB, variable, what string) string {
	t.Helper()
	p := os.Getenv(variable)
	if p == "" {
		missing(t, variable)
		t.Skipf("%s not set; it names %s, the reference this test compares against", variable, what)
	}
	return p
}

func missing(t testing.TB, name string) {
	t.Helper()
	if Required() {
		t.Fatalf("%s is a required reference tool (CGHTS_REQUIRE_REFERENCE_TOOLS is set) and is not available", name)
	}
}
