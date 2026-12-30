# sml-bio

[![CI](https://github.com/sjqtentacles/sml-bio/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-bio/actions/workflows/ci.yml)

A bioinformatics sequence toolkit in pure Standard ML — FASTA/FASTQ parsing,
DNA reverse complement and GC content, and pairwise sequence alignment
(global **Needleman-Wunsch** and local **Smith-Waterman**). No FFI, no external
dependencies, and **deterministic**, byte-identically under both
[MLton](http://mlton.org/) and [Poly/ML](https://www.polyml.org/).

## Status

- 108 assertions, green on MLton and Poly/ML.
- Basis library only; no vendored dependencies, builds standalone.
- Pure and deterministic across compilers: no FFI, no wall-clock, no ambient
  randomness, no threads. Parsing a given text always yields the same records,
  and every alignment is byte-identical across runs and compilers — the
  traceback uses a fixed tie-break priority (diagonal > up > left) so the
  gapped output strings never depend on the compiler.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-bio
smlpkg sync
```

Include the MLB from your own:

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-bio/... (via smlpkg)
in
  ...
end
```

This brings `structure Bio` into scope.

## Quick start

```sml
(* parse FASTA / FASTQ text into record lists *)
val recs = Bio.parseFasta ">seq1 desc\nACGT\nGGCC\n"   (* [{id="seq1", seq="ACGTGGCC"}] *)
val rds  = Bio.parseFastq "@r1\nACGT\n+\nIIII\n"        (* [{id="r1", seq="ACGT", qual="IIII"}] *)

(* DNA helpers *)
val rc = Bio.revComp "ATGGCC"     (* "GGCCAT"  -- reverse complement, case-preserving *)
val gc = Bio.gcContent "GGCCAT"   (* 0.6666... -- fraction G+C, compare with tolerance *)

(* pairwise alignment with a scoring config *)
val sc = { match = 1, mismatch = ~1, gap = ~1 }
val g  = Bio.needlemanWunsch sc "GATTACA" "GCATGCU"   (* global: {score=0, a, b} *)
val l  = Bio.smithWaterman   sc "GGGGACGTGGGG" "TTTTACGTTTTT"
                                  (* local: {score=4, a="ACGT", b="ACGT"} *)
```

## API (`signature BIO`)

```sml
type fasta     = { id : string, seq : string }
type fastq     = { id : string, seq : string, qual : string }
type scoring   = { match : int, mismatch : int, gap : int }
type alignment = { score : int, a : string, b : string }

exception BadFastq of { line : int, msg : string }   (* malformed FASTQ record *)
exception ScoreRange                                  (* optimal score exceeds 32 bits *)

val parseFasta      : string -> fasta list
val parseFastq      : string -> fastq list
val revComp         : string -> string                       (* DNA reverse complement *)
val gcContent       : string -> real                          (* fraction G+C (real)    *)
val needlemanWunsch : scoring -> string -> string -> alignment (* global alignment       *)
val smithWaterman   : scoring -> string -> string -> alignment (* local alignment        *)
```

### Conventions

- **FASTA**: a record begins at a `>` header line; every following non-header
  line is concatenated onto that record's sequence (multi-line sequences join
  with no separator, and spaces, tabs and CRs inside them are dropped). The
  `id` is the first word after `>`. Blank lines, `;` comment lines and any
  preamble before the first `>` are ignored.
  Records are returned in file order.
- **FASTQ**: records are read in strict 4-line groups (`@`header / sequence /
  `+` / quality). The `id` is the first word after `@`, and blanks at the
  end of the `seq` and `qual` lines are dropped. Blank lines between
  records are skipped and a trailing partial group is dropped. A complete group
  with a missing `@` or `+` marker, or with `seq` and `qual` of different
  lengths, raises `BadFastq` with the 1-based line number.
- **`revComp`** reverses the string and complements each base
  (A↔T, C↔G). The ambiguity base **N maps to N**. **Case is preserved**:
  lower-case bases complement to lower-case bases, so `revComp` is an
  involution (`revComp (revComp s) = s`) on `{A,C,G,T,N}` in either case. Any
  other character is passed through unchanged.
- **`gcContent`** is `(#G + #C) / |s|` (G/C counted in either case), returned
  as a `real`. The empty string yields `0.0`. Non-ACGT characters still count
  toward the denominator. Because `Real.toString` differs between compilers,
  **compare GC values with a tolerance**, never by stringifying them.
- **Alignment** uses a linear gap model: each gap column contributes `gap` to
  the score. Scores are exact `int`; an optimal score outside the 32-bit range
  raises `ScoreRange` on both compilers. Aligned rows `a`/`b` are equal length and
  use the ASCII `-` for gaps; stripping the gaps from each row recovers the
  aligned (sub)sequence. When several moves tie for the optimal score, the
  traceback prefers **diagonal > up > left**, making the output deterministic
  across compilers. Smith-Waterman floors cell scores at `0`; an all-zero
  matrix yields score `0` with empty aligned strings.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite (108 assertions): FASTA parsing of
multi-record, multi-line files (with blank-line and preamble handling), FASTQ
4-line record parsing (id/seq/qual), `revComp` known small cases plus the
involution law and case/`N` handling, `gcContent` on known sequences (tolerance
compare on the real), Needleman-Wunsch known optimal global scores with valid
tracebacks (equal-length rows that ungap to the inputs), and Smith-Waterman
known optimal local scores including the all-zero (no positive score) case.

## Example

`make example` parses small FASTA/FASTQ snippets and prints reverse complements,
GC content, and both global and local alignments (byte-identical under MLton and
Poly/ML):

```
=== sml-bio demo ==============================================

FASTA input parsed into records (id, length, seq):
  gene_a  (len 30)  ATGGCCATTGTAATGGGCCGCTGAAAGGGT
  gene_b  (len 15)  TTGCCAACGTNNGCC

FASTQ input parsed into records (id, seq, qual):
  read_1
    seq:  ACGTACGTAC
    qual: IIIIFFF###
  read_2
    seq:  GGGCCCAAAT
    qual: !!!!!!!!##

Reverse complement and GC content:
  ATGGCCATTGTAATG  revComp -> CATTACAATGGCCAT   GC = 0.40
  TTGCCAACGTNNGCC  revComp -> GGCNNACGTTGGCAA   GC = 0.53
  acgtACGT  revComp -> ACGTacgt   GC = 0.50

Global alignment (Needleman-Wunsch, match +1 / mismatch -1 / gap -1):
  GATTACA  vs  GCATGCU  (score 0)
    G-ATTACA
    GCA-TGCU
  ACGTACGT vs  ACGGTACGT  (score 7)
    AC-GTACGT
    ACGGTACGT

Local alignment (Smith-Waterman, same scoring):
  GGGGACGTGGGG vs TTTTACGTTTTT  (score 4)
    ACGT
    ACGT
  TTACGGT vs ACGG  (score 4)
    ACGG
    ACGG

===============================================================
```

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator can crash on some inputs. See
`.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
