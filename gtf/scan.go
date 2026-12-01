package gtf

import (
	"bufio"
	"fmt"
	"io"
	"strconv"
	"strings"

	"github.com/compgenlab/cghts/bed"
)

// GeneRef is a gene's identity without its structure: the pair a membership
// question is asked in terms of.
type GeneRef struct {
	GeneID   string
	GeneName string
}

// ScanGenes streams the distinct genes out of a GTF, calling visit once per
// gene_id in the order each is first seen. Stops and returns visit's error.
//
// Separate from NewAnnotationSource because the two want different things from
// the same file. Building the model means holding every transcript, exon and CDS
// of every gene in memory to answer positional queries; a caller that only wants
// to know which genes exist pays gigabytes for an answer that is a few megabytes
// of strings. GENCODE v48 is ~1.7M rows and ~78k genes.
//
// Only the identity columns are read, so this does not apply the requiredTags
// filter or any of the biotype derivation — a gene present in the file is
// reported, whatever a downstream annotator would do with its features.
//
// Deduplication is by gene_id, not by (ref, gene_id) as the model uses: a gene
// listed on two contigs is one gene to anybody asking whether a symbol exists,
// and reporting it twice would only make callers dedupe again.
func ScanGenes(r io.Reader, visit func(GeneRef) error) error {
	seen := make(map[string]bool)

	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 0, 64*1024), 16*1024*1024)
	for sc.Scan() {
		line := sc.Text()
		if len(line) == 0 || line[0] == '#' {
			continue
		}
		cols := strings.Split(line, "\t")
		if len(cols) < 9 {
			continue
		}
		a := parseAttributes(cols[8])
		if a.geneID == "" {
			continue
		}
		if seen[a.geneID] {
			continue
		}
		seen[a.geneID] = true

		name := a.geneName
		if name == "" {
			name = a.gene // RefSeq GTFs use "gene" rather than "gene_name"
		}
		if err := visit(GeneRef{GeneID: a.geneID, GeneName: name}); err != nil {
			return err
		}
	}
	return sc.Err()
}

// TrimGeneIDVersion removes the version suffix an Ensembl or GENCODE gene_id
// carries: ENSG00000141510.17 → ENSG00000141510.
//
// The suffix counts the revisions of a gene's model, not the gene, so two
// releases name the same gene differently and a list written against one stops
// matching the other. Nothing that asks "is this gene in my set" wants that.
//
// The rule is a literal ".", one or more digits, and then either end-of-string
// or "_" — the second case being GENCODE's pseudoautosomal ids, where the suffix
// is in the middle: ENSG00000182378.14_PAR_Y → ENSG00000182378_PAR_Y.
//
// Deliberately not restricted to ids that look Ensembl. An id this over-trims is
// over-trimmed identically wherever the rule is applied, so both sides of a
// comparison still agree — which is the property that matters, and one a
// prefix test would give up in exchange for nothing.
func TrimGeneIDVersion(id string) string {
	for i := 0; i < len(id); i++ {
		if id[i] != '.' {
			continue
		}
		j := i + 1
		for j < len(id) && id[j] >= '0' && id[j] <= '9' {
			j++
		}
		if j == i+1 {
			continue // "." with no digits after it
		}
		if j == len(id) || id[j] == '_' {
			return id[:i] + id[j:]
		}
	}
	return id
}

// Feature is one row of a GTF with the identity columns a per-row consumer
// needs: where it lies and which gene and transcript it belongs to.
// Coordinates are 0-based half-open, as in the model. GeneName falls back to
// RefSeq's "gene" key, as the model's does.
type Feature struct {
	Ref    string
	Type   string // column 3: exon, CDS, gene, transcript, ...
	Start  int
	End    int
	Strand bed.Strand

	GeneID         string
	GeneName       string
	GeneType       string // gene_type or gene_biotype
	GeneStatus     string
	TranscriptID   string
	TranscriptName string
	TranscriptType string // transcript_type or transcript_biotype
}

// ScanFeatures streams a GTF row by row, calling visit for every feature row
// that carries a gene_id, in file order. Stops and returns visit's error.
//
// It is to the model what ScanGenes is to gene names: what a caller wants when
// it would otherwise build an AnnotationSource only to walk every exon of it
// once. The model keeps every row's attributes (and their source lines) to
// answer positional queries -- gigabytes for GENCODE -- where a row here is a
// handful of strings, and holding only the rows a caller keeps is its choice.
//
// requiredTags is the model's --gtf-tag filter: a row lacking any of the
// listed `tag` values is skipped. Nothing is aggregated across rows, so a
// gene-level attribute that only some rows carry (RefSeq puts gene_biotype on
// the gene row alone) is reported as the rows carry it; the caller backfills,
// as the model does.
func ScanFeatures(r io.Reader, requiredTags []string, visit func(Feature) error) error {
	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 0, 64*1024), 16*1024*1024)
	lineNo := 0
	for sc.Scan() {
		lineNo++
		line := sc.Text()
		if len(line) == 0 || line[0] == '#' {
			continue
		}
		cols := strings.Split(line, "\t")
		if len(cols) < 9 {
			continue
		}
		start, err := strconv.Atoi(cols[3])
		if err != nil {
			return fmt.Errorf("line %d: bad start %q", lineNo, cols[3])
		}
		end, err := strconv.Atoi(cols[4])
		if err != nil {
			return fmt.Errorf("line %d: bad end %q", lineNo, cols[4])
		}
		a := parseAttributes(cols[8])
		if a.geneID == "" {
			continue
		}
		if len(requiredTags) > 0 && !hasAllTags(a.tags, requiredTags) {
			continue
		}
		f := Feature{
			Ref: cols[0], Type: cols[2], Start: start - 1, End: end,
			Strand: bed.ParseStrand(cols[6]),
			GeneID: a.geneID, GeneName: a.geneName, GeneType: a.bioType, GeneStatus: a.status,
			TranscriptID: a.transcriptID,
		}
		if f.GeneName == "" {
			f.GeneName = a.gene
		}
		for _, kv := range a.attrs {
			switch kv[0] {
			case "transcript_name":
				f.TranscriptName = kv[1]
			case "transcript_type", "transcript_biotype":
				f.TranscriptType = kv[1]
			}
		}
		if err := visit(f); err != nil {
			return err
		}
	}
	return sc.Err()
}
