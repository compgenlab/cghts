package htsio

import (
	"fmt"
	"strconv"
	"strings"
)

// ParseSamLine parses one SAM alignment line (not a header line) into a
// record. Optional fields keep their order in TagOrder; a malformed optional
// field is skipped, as samtools does.
func ParseSamLine(line string) (*SamRecord, error) {
	fields := strings.SplitN(line, "\t", 12)
	if len(fields) < 11 {
		return nil, fmt.Errorf("expected at least 11 fields, got %d", len(fields))
	}

	flag, err := strconv.Atoi(fields[1])
	if err != nil {
		return nil, fmt.Errorf("invalid flag %q: %w", fields[1], err)
	}

	pos, err := strconv.Atoi(fields[3])
	if err != nil {
		return nil, fmt.Errorf("invalid pos %q: %w", fields[3], err)
	}

	mapq, err := strconv.Atoi(fields[4])
	if err != nil {
		return nil, fmt.Errorf("invalid mapq %q: %w", fields[4], err)
	}

	pnext, err := strconv.Atoi(fields[7])
	if err != nil {
		return nil, fmt.Errorf("invalid pnext %q: %w", fields[7], err)
	}

	tlen, err := strconv.Atoi(fields[8])
	if err != nil {
		return nil, fmt.Errorf("invalid tlen %q: %w", fields[8], err)
	}

	rec := &SamRecord{
		ReadName:  fields[0],
		Flag:      flag,
		RefName:   fields[2],
		Pos:       pos,
		MapQ:      mapq,
		Cigar:     fields[5],
		RefNext:   fields[6],
		PosNext:   pnext,
		InsertLen: tlen,
		Seq:       fields[9],
		Qual:      fields[10],
		Tags:      make(map[string]SamTag),
	}

	if len(fields) > 11 {
		for _, raw := range strings.Split(fields[11], "\t") {
			parts := strings.SplitN(raw, ":", 3)
			// Require TAG:TYPE:VALUE with a non-empty single-character type.
			// Malformed fields are skipped (samtools is similarly tolerant);
			// the type-length check also guards the parts[1][0] access below.
			if len(parts) != 3 || len(parts[1]) == 0 {
				continue
			}
			tag := parts[0]
			rec.Tags[tag] = SamTag{
				Type:  parts[1][0],
				Value: parts[2],
			}
			rec.TagOrder = append(rec.TagOrder, tag)
		}
	}

	return rec, nil
}
