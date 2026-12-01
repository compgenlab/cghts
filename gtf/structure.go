package gtf

import (
	"fmt"
	"io"
	"slices"

	"github.com/compgenlab/cghts/bed"
)

// Interval is a 0-based half-open interval on a chromosome.
type Interval struct{ Start, End int }

// TranscriptStructure is a transcript's shape and nothing else: its exons,
// sorted and merged, so the gaps between consecutive ones are its introns.
// Two exons that abut merge into one -- an intron of length zero cannot be
// spliced out.
type TranscriptStructure struct {
	ID    string
	Name  string // transcript_name, if the file has it
	Type  string // transcript_type or transcript_biotype
	Exons []Interval
}

// GeneStructure is a gene's identity and its transcripts' structures.
// Start/End are the gene's first row's extent, widened by its exons, as the
// model's Gene is.
type GeneStructure struct {
	Ref         string
	ID          string
	Name        string
	Type        string // gene_type or gene_biotype
	Status      string
	Strand      bed.Strand
	Start, End  int
	Transcripts []*TranscriptStructure // first-seen order
}

// ScanGeneStructures streams a GTF's genes, each with its transcripts'
// structures, calling visit once per gene when the gene is complete: none of
// its rows can follow. It holds only the genes still open, not the file.
//
// A gene is complete when a row on its chromosome starts at or past the end
// its gene row declared, when the chromosome changes, or
// at the end of the file. That serves both orders GTFs come in: grouped by
// gene (GENCODE and Ensembl as distributed) and sorted by position (any GTF
// prepared for tabix), where overlapping genes' rows interleave; memory is
// the genes overlapping the current position. A GTF without gene rows
// (UCSC's exon-only output, StringTie's transcript and exon rows) declares no
// gene extent, so its genes complete at the chromosome change, holding one
// chromosome at most. Genes are visited in the
// order first seen.
//
// A gene that turns up again after it was visited -- a row outside its gene
// row's extent, or a chromosome whose rows are not together -- is an error
// naming it, not a second, partial gene.
//
// Grouping follows the model: genes by (chromosome, gene_id), so a gene_id
// reused on another contig stays a separate gene; transcripts by
// transcript_id within their gene; the --gtf-tag filter applied per row.
// Gene name, type and status are backfilled from whichever of the gene's rows
// carries them (RefSeq writes gene_biotype on the gene row alone). Exon rows
// without a transcript_id set the gene's extent but belong to no transcript.
// Stops and returns visit's error.
func ScanGeneStructures(r io.Reader, requiredTags []string, visit func(*GeneStructure) error) error {
	type openGene struct {
		g        *GeneStructure
		key      string
		declared int // end per its gene row; -1 when it has none
		txs      map[string]*TranscriptStructure
		done     bool
	}
	var queue []*openGene // first-seen order
	open := map[string]*openGene{}
	emitted := map[string]bool{}
	curRef := ""

	// flush visits the completed genes at the head of the queue, so genes go
	// out in first-seen order.
	flush := func() error {
		for len(queue) > 0 && queue[0].done {
			og := queue[0]
			queue = queue[1:]
			delete(open, og.key)
			emitted[og.key] = true
			for _, t := range og.g.Transcripts {
				t.Exons = MergeIntervals(t.Exons)
			}
			if err := visit(og.g); err != nil {
				return err
			}
		}
		return nil
	}
	closeAll := func() error {
		for _, og := range queue {
			og.done = true
		}
		return flush()
	}

	err := ScanFeatures(r, requiredTags, func(f Feature) error {
		if f.Ref != curRef {
			if err := closeAll(); err != nil {
				return err
			}
			curRef = f.Ref
		}
		// A row starting at or past a gene's declared end cannot be one of
		// its rows.
		for _, og := range queue {
			if !og.done && og.declared >= 0 && f.Start >= og.declared {
				og.done = true
			}
		}
		key := f.Ref + "\t" + f.GeneID
		og := open[key]
		if og == nil {
			if emitted[key] {
				return fmt.Errorf("gene %s on %s has a row at %d after it was complete: a row lies outside its gene row's extent, or %s's rows are not together", f.GeneID, f.Ref, f.Start+1, f.Ref)
			}
			og = &openGene{key: key, declared: -1, txs: map[string]*TranscriptStructure{},
				g: &GeneStructure{Ref: f.Ref, ID: f.GeneID, Name: f.GeneName, Type: f.GeneType,
					Status: f.GeneStatus, Strand: f.Strand, Start: f.Start, End: f.End}}
			open[key] = og
			queue = append(queue, og)
		} else {
			og.done = false // a row of its own: still open
			g := og.g
			if g.Type == "" {
				g.Type = f.GeneType
			}
			if g.Status == "" {
				g.Status = f.GeneStatus
			}
			if g.Name == "" {
				g.Name = f.GeneName
			}
		}
		g := og.g
		switch f.Type {
		case "gene":
			// Only a gene row declares the whole gene: a transcript row
			// covers its own transcript, and in a position-sorted file a later
			// transcript of the gene may start beyond it.
			og.declared = max(og.declared, f.End)
		case "exon":
			g.Start, g.End = min(g.Start, f.Start), max(g.End, f.End)
			if f.TranscriptID != "" {
				t := og.txs[f.TranscriptID]
				if t == nil {
					t = &TranscriptStructure{ID: f.TranscriptID, Name: f.TranscriptName, Type: f.TranscriptType}
					og.txs[f.TranscriptID] = t
					g.Transcripts = append(g.Transcripts, t)
				}
				t.Exons = append(t.Exons, Interval{f.Start, f.End})
			}
		}
		return flush()
	})
	if err != nil {
		return err
	}
	return closeAll()
}

// Structures is every gene of a GTF as structures, from LoadStructures. The
// Has* fields say whether any gene or transcript carried the attribute, so a
// caller can tell an absent column from an empty value.
type Structures struct {
	Genes                                    []*GeneStructure // first-seen order
	HasType, HasStatus, HasTxName, HasTxType bool
}

// LoadStructures collects ScanGeneStructures into memory, for a caller that
// needs every gene at once (a read-counting pass that writes its table at
// the end). Intervals and identities only: a small fraction of the full
// model, which keeps every row's attributes -- gigabytes for GENCODE.
func LoadStructures(r io.Reader, requiredTags []string) (*Structures, error) {
	out := &Structures{}
	err := ScanGeneStructures(r, requiredTags, func(g *GeneStructure) error {
		out.Genes = append(out.Genes, g)
		out.HasType = out.HasType || g.Type != ""
		out.HasStatus = out.HasStatus || g.Status != ""
		for _, t := range g.Transcripts {
			out.HasTxName = out.HasTxName || t.Name != ""
			out.HasTxType = out.HasTxType || t.Type != ""
		}
		return nil
	})
	if err != nil {
		return nil, err
	}
	return out, nil
}

// ExonUnion returns the bases any of the gene's transcripts has as exon,
// sorted and merged.
func (g *GeneStructure) ExonUnion() []Interval {
	var all []Interval
	for _, t := range g.Transcripts {
		all = append(all, t.Exons...)
	}
	return MergeIntervals(all)
}

// MergeIntervals sorts intervals and merges those that overlap or abut. The
// input is not modified.
func MergeIntervals(in []Interval) []Interval {
	xs := slices.Clone(in)
	slices.SortFunc(xs, func(a, b Interval) int {
		if a.Start != b.Start {
			return a.Start - b.Start
		}
		return a.End - b.End
	})
	out := xs[:0]
	for _, x := range xs {
		if n := len(out); n > 0 && x.Start <= out[n-1].End {
			out[n-1].End = max(out[n-1].End, x.End)
			continue
		}
		out = append(out, x)
	}
	return out
}

// Fits reports whether a read could have come from the transcript. segments
// are the read's reference spans between intron skips (N), deletions included,
// in order -- htsio's SamRecord.SplicedSegments. The read fits when each
// segment lies within a single exon and each skip between two segments is
// exactly one of the transcript's introns: from the end of one exon to the
// start of the next.
//
// So a read running into an intron fits a transcript that retains it and not
// the spliced one; a shifted or unannotated junction, or a skipped exon, fits
// neither. Equivalently, over the read's own span, the bases it covers are
// exactly the transcript's exonic bases. Soft clips and insertions cover no
// reference and are not judged. No segments fit nothing.
//
// For a fragment of several reads, it fits when every read does.
func (t *TranscriptStructure) Fits(segments []Interval) bool {
	prev := -1
	for k, s := range segments {
		// The exon holding the segment's first base.
		j, _ := slices.BinarySearchFunc(t.Exons, s.Start, func(e Interval, p int) int {
			if e.End <= p {
				return -1
			}
			return 1
		})
		if j == len(t.Exons) || t.Exons[j].Start > s.Start || s.End > t.Exons[j].End {
			return false
		}
		if k > 0 && (j != prev+1 || segments[k-1].End != t.Exons[prev].End || s.Start != t.Exons[j].Start) {
			return false
		}
		prev = j
	}
	return len(segments) > 0
}
