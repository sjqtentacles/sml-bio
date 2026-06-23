(* demo.sml

   A tour of `sml-bio`: parses a small FASTA and FASTQ snippet, shows DNA
   reverse complement and GC content, and runs both pairwise aligners
   (global Needleman-Wunsch and local Smith-Waterman). The output is fully
   deterministic and byte-identical across MLton and Poly/ML -- no clocks, no
   randomness.

   Build and run with `make example`. *)

structure B = Bio

fun line s = print (s ^ "\n")

(* A fixed two-place rounding of a real in [0,1], done with integer math so the
   printed value is byte-identical across compilers (no Real.toString). *)
fun pct r =
  let
    val hundredths = Real.round (r * 100.0)
    val whole = hundredths div 100
    val frac = hundredths mod 100
    val fracStr = (if frac < 10 then "0" else "") ^ Int.toString frac
  in
    Int.toString whole ^ "." ^ fracStr
  end

val () = line "=== sml-bio demo =============================================="
val () = line ""

val fastaText =
  ">gene_a hypothetical\n\
  \ATGGCCATTGTAATG\n\
  \GGCCGCTGAAAGGGT\n\
  \>gene_b\n\
  \TTGCCAACGTNNGCC\n"

val () = line "FASTA input parsed into records (id, length, seq):"
val recs = B.parseFasta fastaText
val () =
  List.app
    (fn { id, seq } =>
       line ("  " ^ id ^ "  (len " ^ Int.toString (String.size seq) ^ ")  "
             ^ seq))
    recs
val () = line ""

val fastqText =
  "@read_1 instrument:run\n\
  \ACGTACGTAC\n\
  \+\n\
  \IIIIFFF###\n\
  \@read_2\n\
  \GGGCCCAAAT\n\
  \+\n\
  \!!!!!!!!##\n"

val () = line "FASTQ input parsed into records (id, seq, qual):"
val () =
  List.app
    (fn { id, seq, qual } =>
       (line ("  " ^ id);
        line ("    seq:  " ^ seq);
        line ("    qual: " ^ qual)))
    (B.parseFastq fastqText)
val () = line ""

val () = line "Reverse complement and GC content:"
val () =
  List.app
    (fn s =>
       line ("  " ^ s ^ "  revComp -> " ^ B.revComp s
             ^ "   GC = " ^ pct (B.gcContent s)))
    [ "ATGGCCATTGTAATG", "TTGCCAACGTNNGCC", "acgtACGT" ]
val () = line ""

val unit : B.scoring = { match = 1, mismatch = ~1, gap = ~1 }

fun showAlign (label, al : B.alignment) =
  (line ("  " ^ label ^ "  (score " ^ Int.toString (#score al) ^ ")");
   line ("    " ^ #a al);
   line ("    " ^ #b al))

val () = line "Global alignment (Needleman-Wunsch, match +1 / mismatch -1 / gap -1):"
val () = showAlign ("GATTACA  vs  GCATGCU", B.needlemanWunsch unit "GATTACA" "GCATGCU")
val () = showAlign ("ACGTACGT vs  ACGGTACGT", B.needlemanWunsch unit "ACGTACGT" "ACGGTACGT")
val () = line ""

val () = line "Local alignment (Smith-Waterman, same scoring):"
val () = showAlign ("GGGGACGTGGGG vs TTTTACGTTTTT",
                    B.smithWaterman unit "GGGGACGTGGGG" "TTTTACGTTTTT")
val () = showAlign ("TTACGGT vs ACGG", B.smithWaterman unit "TTACGGT" "ACGG")
val () = line ""
val () = line "==============================================================="
