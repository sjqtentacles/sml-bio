(* support.sml -- shared helpers for the sml-bio tests.

   Almost everything in this library is exact: parsed records are string
   structures and alignment scores are `int`, so those comparisons use the
   harness's structural `checkString`/`checkInt` with no epsilon. The single
   exception is `gcContent`, which returns a `real`; `Real.toString` differs
   between MLton and Poly/ML, so GC checks go through an explicit tolerance
   (`checkApprox`) and never stringify the value.

   `ungap` strips the '-' gap columns from an aligned string, used to verify
   that a traceback reconstructs its input (sub)sequence. *)

structure Support =
struct
  structure B = Bio

  val eps = 1E~9
  fun approx (a, b) = Real.abs (a - b) <= eps
  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  (* Remove ASCII '-' gap characters from an aligned string. *)
  fun ungap s =
    String.implode (List.filter (fn c => c <> #"-") (String.explode s))
end
