(* bio.sig

   A small, pure bioinformatics sequence toolkit: FASTA/FASTQ parsing, DNA
   reverse complement and GC content, and pairwise sequence alignment
   (global Needleman-Wunsch and local Smith-Waterman).

   Everything is built on Basis-library `string`/`int`/`real` values threaded
   through pure helpers, so the structure is deterministic and behaves
   identically under MLton and Poly/ML. There is no FFI, no wall-clock, no
   ambient randomness, and no threads: parsing a given text always yields the
   same records, and every alignment is byte-identical across runs, machines,
   and compilers.

   Alignment scores are `int`. The dynamic-programming matrices use the
   default Basis `int` (32-bit under MLton), which is far more than enough for
   the modest sequence lengths this library targets; an optimal score outside
   the 32-bit range raises `ScoreRange` on every compiler. Only `gcContent`
   returns a `real`; callers comparing it should use a tolerance rather than equality,
   since real formatting differs across compilers.

   Determinism of traceback: when several moves achieve the optimal score, the
   traceback uses a fixed tie-break priority of diagonal > up > left, so the
   aligned strings (`a`, `b`) are byte-identical under every compiler. *)

signature BIO =
sig
  (* A FASTA record: a header `id` (the text after '>' on the header line, up
     to the next whitespace) and the concatenated sequence `seq`. *)
  type fasta = { id : string, seq : string }

  (* A FASTQ record: header `id`, the sequence `seq`, and the per-base quality
     string `qual` (same length as `seq`). *)
  type fastq = { id : string, seq : string, qual : string }

  (* Scoring configuration for the alignment algorithms: the reward for a
     match, the penalty for a mismatch, and the penalty for a gap. By
     convention `match` is positive and `mismatch`/`gap` are negative (or
     zero), but any ints are accepted. The gap cost is linear: each gap column
     contributes `gap` to the score. *)
  type scoring = { match : int, mismatch : int, gap : int }

  (* An alignment result: the optimal `score` and the two aligned strings `a`
     and `b`, which are the same length and use the ASCII '-' character to mark
     gap columns. Removing every '-' from `a`/`b` recovers the (sub)sequence
     that was aligned. *)
  type alignment = { score : int, a : string, b : string }

  (* Raised by `parseFastq` on a malformed record; `line` is 1-based. *)
  exception BadFastq of { line : int, msg : string }

  (* Raised by the aligners when the optimal score is beyond +/-(2^31 - 1).
     Extreme penalties (say ~1000000000 to rule a move out) are fine as long as
     the optimal score fits. *)
  exception ScoreRange

  (* `parseFasta text` parses FASTA-format `text` into records. A record starts
     at a '>' header line; every subsequent non-header line is appended to that
     record's sequence (multi-line sequences are concatenated with no
     separator). Spaces, tabs and CRs inside sequence lines are dropped. The
     `id` is the first whitespace-delimited word after '>'. Blank lines, comment
     lines starting with ';', and leading text before the first '>' are ignored.
     Records come back in file order. *)
  val parseFasta : string -> fasta list

  (* `parseFastq text` parses FASTQ-format `text` into records. Records are
     read in strict 4-line groups: a '@' header line, the sequence line, a '+'
     separator line, and the quality line. The `id` is the first
     whitespace-delimited word after '@'. Spaces, tabs and CRs at the end of
     the sequence and quality lines are dropped. Blank lines before a header or
     at the end of the text are skipped, and a trailing partial group is dropped.
     Raises `BadFastq` when a complete group lacks its '@' or '+' marker or its
     sequence and quality lengths differ. Records come back in file order. *)
  val parseFastq : string -> fastq list

  (* `revComp s` is the reverse complement of the DNA string `s`: the string is
     reversed and each base is complemented (A<->T, C<->G, G<->C, T<->A). The
     ambiguity base N (and n) maps to N/n. Case is preserved: lower-case bases
     complement to lower-case bases. Any other character is passed through
     unchanged. `revComp` is therefore an involution on strings drawn from
     {A,C,G,T,N} in either case: `revComp (revComp s) = s`. *)
  val revComp : string -> string

  (* `gcContent s` is the fraction of bases in `s` that are G or C (either
     case), i.e. (#G + #C) / |s|, as a `real`. The empty string yields 0.0.
     Characters other than A/C/G/T (in either case) still count toward the
     denominator |s|. *)
  val gcContent : string -> real

  (* `needlemanWunsch sc a b` computes the optimal *global* alignment of `a`
     and `b` under scoring `sc` (Needleman-Wunsch, linear gap). Returns the
     optimal score together with the two gapped, equal-length aligned strings.
     Traceback tie-break priority is diagonal > up > left. *)
  val needlemanWunsch : scoring -> string -> string -> alignment

  (* `smithWaterman sc a b` computes the optimal *local* alignment of `a` and
     `b` under scoring `sc` (Smith-Waterman, linear gap, scores floored at 0).
     Returns the best local score and the gapped aligned substrings achieving
     it. A positive `gap` is honoured, including in gap-only columns at either
     end. An all-zero matrix (e.g. an empty input) yields score 0 and empty
     aligned strings. Traceback tie-break priority is diagonal > up > left. *)
  val smithWaterman : scoring -> string -> string -> alignment
end
