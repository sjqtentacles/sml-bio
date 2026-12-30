(* test_parse.sml -- FASTA and FASTQ parsing.

   FASTA: records start at a '>' header; subsequent non-header lines are
   concatenated (multi-line sequences). The id is the header up to the first
   whitespace. FASTQ: strict 4-line groups (@header / seq / + / qual). *)

structure ParseTests =
struct
  open Support
  structure B = Bio

  (* Two records; the second has its sequence split across three lines. *)
  val fastaText =
    ">seq1 first sequence\n\
    \ACGT\n\
    \>seq2 second\n\
    \AAAA\n\
    \CCCC\n\
    \GGGG\n"

  (* A FASTQ file with two 4-line records. *)
  val fastqText =
    "@read1 desc\n\
    \ACGTACGT\n\
    \+\n\
    \IIIIIIII\n\
    \@read2\n\
    \GGCC\n\
    \+read2\n\
    \!!!!\n"

  fun run () =
    let
      val () = Harness.section "parseFasta: record count and ids"
      val fa = B.parseFasta fastaText
      val () = Harness.checkInt "two FASTA records" (2, List.length fa)
      val r1 = List.nth (fa, 0)
      val r2 = List.nth (fa, 1)
      (* id is the header text up to the first whitespace. *)
      val () = Harness.checkString "record 1 id" ("seq1", #id r1)
      val () = Harness.checkString "record 2 id" ("seq2", #id r2)

      val () = Harness.section "parseFasta: single- and multi-line sequences"
      val () = Harness.checkString "record 1 seq" ("ACGT", #seq r1)
      (* The three lines AAAA/CCCC/GGGG concatenate with no separator. *)
      val () = Harness.checkString "record 2 multi-line seq concatenates"
                 ("AAAACCCCGGGG", #seq r2)

      val () = Harness.section "parseFasta: edge cases"
      val () = Harness.checkInt "empty text -> no records"
                 (0, List.length (B.parseFasta ""))
      (* Blank lines and a leading preamble before the first '>' are ignored. *)
      val withNoise = B.parseFasta "junk before\n\n>only\nAC\n\nGT\n"
      val () = Harness.checkInt "one record despite noise"
                 (1, List.length withNoise)
      val () = Harness.checkString "noise id" ("only", #id (List.hd withNoise))
      val () = Harness.checkString "blank lines skipped in seq"
                 ("ACGT", #seq (List.hd withNoise))
      (* A header with no following sequence yields an empty seq. *)
      val emptySeq = B.parseFasta ">lonely\n"
      val () = Harness.checkString "header with no seq -> empty seq"
                 ("", #seq (List.hd emptySeq))

      val () = Harness.section "parseFastq: record count, ids, seq, qual"
      val fq = B.parseFastq fastqText
      val () = Harness.checkInt "two FASTQ records" (2, List.length fq)
      val q1 = List.nth (fq, 0)
      val q2 = List.nth (fq, 1)
      val () = Harness.checkString "read1 id" ("read1", #id q1)
      val () = Harness.checkString "read1 seq" ("ACGTACGT", #seq q1)
      val () = Harness.checkString "read1 qual" ("IIIIIIII", #qual q1)
      val () = Harness.checkString "read2 id" ("read2", #id q2)
      val () = Harness.checkString "read2 seq" ("GGCC", #seq q2)
      val () = Harness.checkString "read2 qual" ("!!!!", #qual q2)
      (* seq and qual line up in length, per FASTQ. *)
      val () = Harness.checkInt "read1 seq/qual same length"
                 (String.size (#seq q1), String.size (#qual q1))

      val () = Harness.section "parseFastq: empty text"
      val () = Harness.checkInt "empty FASTQ -> no records"
                 (0, List.length (B.parseFastq ""))

      val () = Harness.section "parseFasta: blanks and comments in sequences"
      fun fasta s = List.map (fn { id, seq } => id ^ "=" ^ seq) (B.parseFasta s)
      val () = Harness.checkStringList "trailing space dropped"
                 (["a=ACGT"], fasta ">a\nACGT \n")
      val () = Harness.checkStringList "whitespace-only line and inner tab dropped"
                 (["a=ACGT"], fasta ">a\nAC\n \nG\tT\n")
      val () = Harness.checkStringList "';' comment lines skipped"
                 (["a=ACGT"], fasta ">a\nAC\n;note\nGT\n")
      val () = Harness.checkStringList "space after '>'"
                 (["id=AC", "="], fasta "> id desc\nAC\n>\n")

      val () = Harness.section "parseFastq: blank lines"
      fun fastq s =
        List.map (fn { id, seq, qual } => id ^ "=" ^ seq ^ "/" ^ qual)
          (B.parseFastq s)
      val () = Harness.checkStringList "blank line between records"
                 (["r1=AC/II", "r2=GG/II"],
                  fastq "@r1\nAC\n+\nII\n\n@r2\nGG\n+\nII\n")
      val () = Harness.checkStringList "only blank lines" ([], fastq "\n\n\n\n")
      val () = Harness.checkStringList "extra newlines at the end"
                 (["r1=AC/II"], fastq "@r1\nAC\n+\nII\n\n \n\n\n\n")
      (* Blank lines inside a group are data: a zero-length read. *)
      val () = Harness.checkStringList "zero-length read kept"
                 (["r1=/", "r2=A/I"], fastq "@r1\n\n+\n\n@r2\nA\n+\nI\n")
      val () = Harness.checkStringList "trailing partial group dropped"
                 (["r1=AC/II"], fastq "@r1\nAC\n+\nII\n@r2\nAC\n")

      val () = Harness.checkStringList "blanks at the end of data lines dropped"
                 (["r1=AC/II", "r2=GG/II", "r3=/"],
                  fastq "@r1\nAC \n+\nII\n@r2\nGG\n+\nII\t\n@r3\n \n+\n\n")

      val () = Harness.section "parseFastq: malformed records"
      fun badLine s =
        (ignore (B.parseFastq s); 0) handle B.BadFastq { line, ... } => line
      val () = Harness.checkInt "missing '@' reported at its line"
                 (1, badLine "xr1\nAC\n+\nII\n")
      val () = Harness.checkInt "missing '+' reported at its line"
                 (3, badLine "@r\nAC\nGT\nII\n")
      val () = Harness.checkInt "length mismatch reported at the quality line"
                 (4, badLine "@r\nACGT\n+\nII\n")
      val () = Harness.checkInt "line numbers count skipped blanks"
                 (9, badLine "@r1\nAC\n+\nII\n\n@r2\nGG\n+\nI\n")
    in
      ()
    end
end
