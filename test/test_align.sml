(* test_align.sml -- Needleman-Wunsch (global) and Smith-Waterman (local).

   Scores are exact integers, so they are compared with checkInt. Tracebacks
   are validated structurally: the two aligned strings have equal length, and
   stripping the '-' gap columns reconstructs the original (sub)sequences. The
   tie-break priority (diagonal > up > left) makes the aligned strings
   byte-identical across compilers, so a few are pinned by exact string. *)

structure AlignTests =
struct
  open Support
  structure B = Bio

  (* match +1, mismatch -1, gap -1 (the classic unit scoring). *)
  val unit : B.scoring = { match = 1, mismatch = ~1, gap = ~1 }
  (* A heavier gap penalty, used to force substitutions over gaps. *)
  val gap2 : B.scoring = { match = 1, mismatch = ~1, gap = ~2 }

  (* Assert an alignment is structurally valid for inputs (a, b): equal-length
     rows, and ungapping each row recovers the corresponding (sub)string. For
     global alignment `ra`/`rb` are the full inputs; for local they are the
     aligned substrings. *)
  fun checkValid (label, al : B.alignment, expectA, expectB) =
    let
      val { a, b, ... } = al
    in
      Harness.checkInt (label ^ ": aligned rows equal length")
        (String.size a, String.size b);
      Harness.checkString (label ^ ": row a ungaps to input") (expectA, ungap a);
      Harness.checkString (label ^ ": row b ungaps to input") (expectB, ungap b)
    end

  fun run () =
    let
      val () = Harness.section "needlemanWunsch: identical sequences"
      (* Identical length-4: four matches at +1 each = 4. *)
      val nw1 = B.needlemanWunsch unit "ACGT" "ACGT"
      val () = Harness.checkInt "NW ACGT/ACGT score = 4" (4, #score nw1)
      val () = checkValid ("NW identical", nw1, "ACGT", "ACGT")
      val () = Harness.checkString "NW identical row a" ("ACGT", #a nw1)
      val () = Harness.checkString "NW identical row b" ("ACGT", #b nw1)

      val () = Harness.section "needlemanWunsch: single substitution"
      (* AAAC vs AAGC: A,A match (+2), A/G mismatch (-1), C match (+1) = 2. *)
      val nw2 = B.needlemanWunsch unit "AAAC" "AAGC"
      val () = Harness.checkInt "NW AAAC/AAGC score = 2" (2, #score nw2)
      val () = checkValid ("NW substitution", nw2, "AAAC", "AAGC")

      val () = Harness.section "needlemanWunsch: gap forced by length diff"
      (* ACGT vs AGT under gap2: best is A | -C | G | T => match,gap,match,match
         = 1 - 2 + 1 + 1 = 1. *)
      val nw3 = B.needlemanWunsch gap2 "ACGT" "AGT"
      val () = Harness.checkInt "NW ACGT/AGT score = 1" (1, #score nw3)
      val () = checkValid ("NW gap", nw3, "ACGT", "AGT")

      val () = Harness.section "needlemanWunsch: empty inputs"
      (* Aligning against empty: all gaps, score = -(len) * |gap|. *)
      val nw4 = B.needlemanWunsch unit "ACGT" ""
      val () = Harness.checkInt "NW ACGT/empty score = -4" (~4, #score nw4)
      val () = checkValid ("NW vs empty", nw4, "ACGT", "")
      val () = Harness.checkString "NW vs empty row b all gaps"
                 ("----", #b nw4)
      val nw5 = B.needlemanWunsch unit "" ""
      val () = Harness.checkInt "NW empty/empty score = 0" (0, #score nw5)

      val () = Harness.section "needlemanWunsch: longer known case"
      (* GATTACA vs GCATGCU, unit scoring. Hand/DP optimal global score = 0. *)
      val nw6 = B.needlemanWunsch unit "GATTACA" "GCATGCU"
      val () = Harness.checkInt "NW GATTACA/GCATGCU score = 0" (0, #score nw6)
      val () = checkValid ("NW classic", nw6, "GATTACA", "GCATGCU")

      val () = Harness.section "smithWaterman: embedded exact match"
      (* The substring ATTACA occurs in both around a common core. Use a clean
         case: best local alignment of a shared run scores +len. *)
      val sw1 = B.smithWaterman unit "TTACGGT" "ACGG"
      (* ACGG is an exact substring of TTACGGT: 4 matches = 4. *)
      val () = Harness.checkInt "SW TTACGGT/ACGG score = 4" (4, #score sw1)
      val () = Harness.checkString "SW local row a = ACGG" ("ACGG", #a sw1)
      val () = Harness.checkString "SW local row b = ACGG" ("ACGG", #b sw1)

      val () = Harness.section "smithWaterman: local beats global"
      (* GGGGACGTGGGG vs TTTTACGTTTTT: only ACGT aligns locally = 4. *)
      val sw2 = B.smithWaterman unit "GGGGACGTGGGG" "TTTTACGTTTTT"
      val () = Harness.checkInt "SW shared ACGT score = 4" (4, #score sw2)
      val () = Harness.checkString "SW shared core a" ("ACGT", #a sw2)
      val () = Harness.checkString "SW shared core b" ("ACGT", #b sw2)
      (* Local aligned substrings ungap to themselves (no gaps here). *)
      val () = Harness.checkString "SW core a ungaps" ("ACGT", ungap (#a sw2))

      val () = Harness.section "smithWaterman: no positive score"
      (* Entirely mismatching short strings -> best local score is 0. *)
      val sw3 = B.smithWaterman unit "AAAA" "TTTT"
      val () = Harness.checkInt "SW AAAA/TTTT score = 0" (0, #score sw3)
      val () = Harness.checkString "SW no-match row a empty" ("", #a sw3)
      val () = Harness.checkString "SW no-match row b empty" ("", #b sw3)

      val () = Harness.section "smithWaterman: empty input"
      val sw4 = B.smithWaterman unit "" "ACGT"
      val () = Harness.checkInt "SW empty score = 0" (0, #score sw4)

      val () = Harness.section "smithWaterman: positive gap score"
      val posGap : B.scoring = { match = 4, mismatch = 0, gap = 2 }
      (* Three gap columns (+2 each) beat one mismatch plus one gap. *)
      val sw5 = B.smithWaterman posGap "AG" "T"
      val () = Harness.checkInt "SW AG/T gap +2 score = 6" (6, #score sw5)
      val () = checkValid ("SW positive gap", sw5, "AG", "T")
      val sw6 = B.smithWaterman posGap "AG" ""
      val () = Harness.checkInt "SW AG/empty gap +2 score = 4" (4, #score sw6)
      val () = checkValid ("SW positive gap vs empty", sw6, "AG", "")
      val sw7 = B.smithWaterman posGap "" "AG"
      val () = Harness.checkInt "SW empty/AG gap +2 score = 4" (4, #score sw7)
      val () = checkValid ("SW empty vs positive gap", sw7, "", "AG")

      val () = Harness.section "scores that could leave the 32-bit range"
      val big : B.scoring = { match = 1073741824, mismatch = 0, gap = 0 }
      fun outOfRange f = (ignore (f ()); false) handle B.ScoreRange => true
      (* 2 * 2^30 = 2^31 is one past the largest 32-bit int. *)
      val () = Harness.check "NW 2^30 * 2 raises ScoreRange"
                 (outOfRange (fn () => B.needlemanWunsch big "AA" "AA"))
      val () = Harness.check "SW 2^30 * 2 raises ScoreRange"
                 (outOfRange (fn () => B.smithWaterman big "AA" "AA"))
      val () = Harness.checkInt "NW 2^30 * 1 still scores"
                 (1073741824, #score (B.needlemanWunsch big "A" "A"))
      val maxed : B.scoring = { match = 0, mismatch = ~1, gap = ~1073741823 }
      val () = Harness.checkInt "NW large gap penalty in range"
                 (~2147483646, #score (B.needlemanWunsch maxed "AA" ""))
      val () = Harness.check "NW large gap penalty out of range"
                 (outOfRange (fn () => B.needlemanWunsch maxed "AAA" ""))

      (* Only the optimal score matters: huge penalties that rule a move out
         must not raise. *)
      val () = Harness.section "prohibitive penalties with a score in range"
      fun scoreOf f = SOME (#score (f ())) handle B.ScoreRange => NONE
      fun same (name, want, f) =
        Harness.check name (scoreOf f = SOME want)
      val noMis : B.scoring = { match = 1, mismatch = ~1000000000, gap = ~1 }
      val noGap : B.scoring = { match = 1, mismatch = ~1, gap = ~1000000000 }
      val () = same ("NW mismatch ~10^9", 5,
                     fn () => B.needlemanWunsch noMis "ACGTACGT" "ACGAACGT")
      val () = same ("SW mismatch ~10^9", 5,
                     fn () => B.smithWaterman noMis "ACGTACGT" "ACGAACGT")
      val () = same ("NW gap ~10^9", 6,
                     fn () => B.needlemanWunsch noGap "ACGTACGT" "ACGAACGT")
      val () = same ("SW gap ~10^9", 6,
                     fn () => B.smithWaterman noGap "ACGTACGT" "ACGAACGT")
      val () = Harness.checkString "NW gap ~10^9 aligns without gaps"
                 ("ACGTACGT",
                  #a (B.needlemanWunsch noGap "ACGTACGT" "ACGAACGT")
                  handle B.ScoreRange => "ScoreRange")
      val () = Harness.check "SW 2^30 per gap column, two columns, raises"
                 (outOfRange (fn () =>
                    B.smithWaterman { match = 0, mismatch = 0, gap = 1073741824 }
                      "A" "C"))
    in
      ()
    end
end
