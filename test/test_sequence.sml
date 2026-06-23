(* test_sequence.sml -- reverse complement and GC content.

   revComp is an involution (revComp (revComp s) = s) on DNA strings and has
   known small cases; case is preserved and N maps to N. gcContent is the only
   real-valued function here, so it is checked with a tolerance, never by
   stringifying the value. *)

structure SequenceTests =
struct
  open Support
  structure B = Bio

  fun run () =
    let
      val () = Harness.section "revComp: known small cases"
      (* ACGT reversed is TGCA, complemented base-by-base after reversal:
         reverse(ACGT)=TGCA, complement(TGCA)=ACGT. *)
      val () = Harness.checkString "revComp ACGT = ACGT" ("ACGT", B.revComp "ACGT")
      val () = Harness.checkString "revComp AAAA = TTTT" ("TTTT", B.revComp "AAAA")
      val () = Harness.checkString "revComp GATTACA"
                 ("TGTAATC", B.revComp "GATTACA")
      val () = Harness.checkString "revComp empty = empty" ("", B.revComp "")
      val () = Harness.checkString "revComp single C = G" ("G", B.revComp "C")

      val () = Harness.section "revComp: N and case handling"
      val () = Harness.checkString "revComp handles N" ("NTGCAN", B.revComp "NTGCAN")
      (* Lower case is preserved: acgt -> acgt (reverse-complement of itself). *)
      val () = Harness.checkString "revComp preserves lower case"
                 ("acgt", B.revComp "acgt")
      val () = Harness.checkString "revComp mixed case"
                 ("tgCA", B.revComp "TGca")

      val () = Harness.section "revComp: involution"
      val s1 = "ACGTACGTNNGGCCATAT"
      val s2 = "atcgNNNGGCCaattCG"
      val () = Harness.checkString "revComp involution s1"
                 (s1, B.revComp (B.revComp s1))
      val () = Harness.checkString "revComp involution s2"
                 (s2, B.revComp (B.revComp s2))

      val () = Harness.section "gcContent: known fractions (tolerance compare)"
      (* GGCC -> 4/4 = 1.0 *)
      val () = checkApprox "gcContent GGCC = 1.0" (1.0, B.gcContent "GGCC")
      (* AATT -> 0/4 = 0.0 *)
      val () = checkApprox "gcContent AATT = 0.0" (0.0, B.gcContent "AATT")
      (* ACGT -> 2/4 = 0.5 *)
      val () = checkApprox "gcContent ACGT = 0.5" (0.5, B.gcContent "ACGT")
      (* GCAAAA -> 2/6 = 1/3 *)
      val () = checkApprox "gcContent GCAAAA = 1/3"
                 (1.0 / 3.0, B.gcContent "GCAAAA")
      (* Lower case counts too: gc -> 2/2 = 1.0 *)
      val () = checkApprox "gcContent lower-case gc = 1.0"
                 (1.0, B.gcContent "gc")
      (* Empty string -> 0.0 (no division by zero). *)
      val () = checkApprox "gcContent empty = 0.0" (0.0, B.gcContent "")
      (* Non-ACGT chars count in the denominator: GCNN -> 2/4 = 0.5 *)
      val () = checkApprox "gcContent GCNN = 0.5" (0.5, B.gcContent "GCNN")
    in
      ()
    end
end
