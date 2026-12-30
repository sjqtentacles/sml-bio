(* bio.sml

   Implementation of `BIO` as a pure, opaque `Bio` structure: FASTA/FASTQ
   parsing, DNA reverse complement and GC content, and the two classic
   dynamic-programming pairwise aligners (Needleman-Wunsch global and
   Smith-Waterman local).

   Everything is Basis-library `string`/`int`/`real` threaded through pure
   helpers. The DP matrices are filled into local `Array2` scratch space that
   never escapes the function, so the structure is referentially transparent
   and produces byte-identical results under MLton and Poly/ML. There is no
   FFI, no wall-clock, no randomness, and no threads.

   Determinism note: traceback always prefers diagonal, then up, then left
   among moves that tie for the optimal score, so the gapped output strings are
   fixed regardless of compiler. *)

structure Bio :> BIO =
struct
  type fasta = { id : string, seq : string }
  type fastq = { id : string, seq : string, qual : string }
  type scoring = { match : int, mismatch : int, gap : int }
  type alignment = { score : int, a : string, b : string }

  exception BadFastq of { line : int, msg : string }
  exception ScoreRange

  (* ---- line / whitespace helpers ---- *)

  fun isSpace c = c = #" " orelse c = #"\t" orelse c = #"\r"

  (* Split text into lines on '\n', dropping a trailing '\r' (CRLF) from each.
     A trailing empty line after a final '\n' is not produced. *)
  fun lines text =
    let
      val raw = String.fields (fn c => c = #"\n") text
      fun stripCR s =
        if s <> "" andalso String.sub (s, String.size s - 1) = #"\r"
        then String.substring (s, 0, String.size s - 1)
        else s
      val stripped = List.map stripCR raw
      (* String.fields yields a trailing "" when text ends in '\n'; drop it so
         "a\n" is one line, not two. *)
      fun dropTrailingEmpty xs =
        List.rev (case List.rev xs of "" :: rest => rest | r => r)
    in
      dropTrailingEmpty stripped
    end

  (* The header id is the first whitespace-delimited word after the first
     char; blanks between the marker and the word are skipped. *)
  fun headerId line =
    let
      val body = String.extract (line, 1, NONE)  (* drop the '>' or '@' *)
      val tok = Substring.takel (fn c => not (isSpace c))
                  (Substring.dropl isSpace (Substring.full body))
    in
      Substring.string tok
    end

  (* ---- FASTA ---- *)

  fun startsWith (ch, s) = s <> "" andalso String.sub (s, 0) = ch

  (* Sequence lines carry no blanks: drop them wherever they occur. *)
  fun stripSpace s = String.translate (fn c => if isSpace c then "" else str c) s

  fun parseFasta text =
    let
      (* ';' lines are comments, not sequence data. *)
      val ls = List.filter (fn l => not (startsWith (#";", l))) (lines text)
      (* Fold over lines, carrying the current open record (if any) and the
         finished records in reverse. A '>' opens a new record; other lines
         extend the current sequence (ignored before the first header). *)
      fun step (line, (cur, acc)) =
        if startsWith (#">", line) then
          let
            val acc' = case cur of NONE => acc | SOME r => r :: acc
          in
            (SOME { id = headerId line, seq = "" }, acc')
          end
        else
          (case cur of
             NONE => (NONE, acc)            (* preamble before first '>' *)
           | SOME { id, seq } =>
               (SOME { id = id, seq = seq ^ stripSpace line }, acc))
      val (cur, acc) = List.foldl step (NONE, []) ls
      val acc' = case cur of NONE => acc | SOME r => r :: acc
    in
      List.rev acc'
    end

  (* ---- FASTQ ---- *)

  (* Blanks at the end of a sequence or quality line are not data: neither
     alphabet contains them. *)
  fun trimRight s = Substring.string (Substring.dropr isSpace (Substring.full s))

  (* Consume the lines in strict 4-line groups: @id / seq / + / qual. Any
     trailing partial group is dropped. Blank lines are skipped only where a
     header is expected: inside a group they are the empty sequence and quality
     of a zero-length read. `n` is the 1-based number of the next line. *)
  fun parseFastq text =
    let
      fun bad (line, msg) = raise BadFastq { line = line, msg = msg }
      fun go (n, h :: rest, acc) =
            if CharVector.all isSpace h then go (n + 1, rest, acc)
            else
              (case rest of
                 s :: p :: q :: rest' =>
                   let val s = trimRight s and q = trimRight q in
                   if not (startsWith (#"@", h)) then
                     bad (n, "header line does not start with '@'")
                   else if not (startsWith (#"+", p)) then
                     bad (n + 2, "separator line does not start with '+'")
                   else if String.size s <> String.size q then
                     bad (n + 3, "quality and sequence lengths differ")
                   else
                     go (n + 4, rest',
                         { id = headerId h, seq = s, qual = q } :: acc)
                   end
               | _ => List.rev acc)
        | go (_, [], acc) = List.rev acc
    in
      go (1, lines text, [])
    end

  (* ---- reverse complement ---- *)

  fun complement c =
    case c of
      #"A" => #"T" | #"T" => #"A" | #"C" => #"G" | #"G" => #"C" | #"N" => #"N"
    | #"a" => #"t" | #"t" => #"a" | #"c" => #"g" | #"g" => #"c" | #"n" => #"n"
    | other => other

  fun revComp s =
    String.implode (List.map complement (List.rev (String.explode s)))

  (* ---- GC content ---- *)

  fun gcContent s =
    let
      val n = String.size s
      fun isGC c = c = #"G" orelse c = #"C" orelse c = #"g" orelse c = #"c"
      val gc = List.foldl (fn (c, acc) => if isGC c then acc + 1 else acc)
                 0 (String.explode s)
    in
      if n = 0 then 0.0 else Real.fromInt gc / Real.fromInt n
    end

  (* ---- shared alignment machinery ----

     Both aligners fill an (m+1) x (n+1) integer score matrix `H` where row i
     corresponds to a[0..i-1] and column j to b[0..j-1], plus a parallel `move`
     matrix recording how each cell's optimum was reached so traceback is
     deterministic. Moves: 0 = diagonal (substitution/match), 1 = up (gap in
     b, consume a[i-1]), 2 = left (gap in a, consume b[j-1]), 3 = stop (only in
     Smith-Waterman, where a 0 floor restarts the local alignment).

     Tie-break priority is diagonal > up > left, applied by testing diagonal
     first and only switching when a later move is strictly greater. *)

  fun explodeVec s = Vector.fromList (String.explode s)

  (* Largest score magnitude that fits the default int on every compiler. *)
  val maxScore = 2147483647

  (* Whether every score an m x n alignment can produce is within +/-maxScore,
     so that plain int arithmetic cannot overflow. An alignment has at most
     min(m,n) diagonal columns, and each one replaces two gap columns, so the
     largest magnitude is reached either by gaps only or by as many diagonals
     as possible. *)
  fun fitsInt ({ match, mismatch, gap } : scoring, m, n) =
    let
      fun mag x = LargeInt.abs (Int.toLarge x)
      val d = LargeInt.max (mag match, mag mismatch)
      val g = mag gap
      val lo = Int.toLarge (Int.min (m, n))
      val hi = Int.toLarge (Int.max (m, n))
    in
      LargeInt.max (g * (lo + hi), d * lo + g * (hi - lo))
        <= Int.toLarge maxScore
    end

  (* Pick the best of three candidate (score, move) options under the fixed
     diagonal > up > left priority; `gt` is the strict order on scores. *)
  fun best3 gt (sd, su, sl) =
    let
      val (best, mv) = (sd, 0)
      val (best, mv) = if gt (su, best) then (su, 1) else (best, mv)
      val (best, mv) = if gt (sl, best) then (sl, 2) else (best, mv)
    in
      (best, mv)
    end

  (* Build the H and move matrices for global (Needleman-Wunsch) alignment.
     The score type is a parameter so that extreme scoring values can be run in
     LargeInt; `gt` is its strict order. *)
  fun nwMatrices { zero, add, gt } (match, mismatch, gap) (av, bv) =
    let
      val m = Vector.length av
      val n = Vector.length bv
      val H = Array2.array (m + 1, n + 1, zero)
      val M = Array2.array (m + 1, n + 1, 0)
      (* First row/column: pure-gap prefixes. *)
      fun initCol i =
        if i > m then ()
        else (Array2.update (H, i, 0, add (Array2.sub (H, i - 1, 0), gap));
              Array2.update (M, i, 0, 1);   (* came from up *)
              initCol (i + 1))
      fun initRow j =
        if j > n then ()
        else (Array2.update (H, 0, j, add (Array2.sub (H, 0, j - 1), gap));
              Array2.update (M, 0, j, 2);   (* came from left *)
              initRow (j + 1))
      val () = (initCol 1; initRow 1)
      fun cell (i, j) =
        let
          val s = if Vector.sub (av, i - 1) = Vector.sub (bv, j - 1)
                  then match else mismatch
          val diag = add (Array2.sub (H, i - 1, j - 1), s)
          val up   = add (Array2.sub (H, i - 1, j), gap)
          val left = add (Array2.sub (H, i, j - 1), gap)
          val (v, mv) = best3 gt (diag, up, left)
        in
          Array2.update (H, i, j, v);
          Array2.update (M, i, j, mv)
        end
      fun fill (i, j) =
        if i > m then ()
        else if j > n then fill (i + 1, 1)
        else (cell (i, j); fill (i, j + 1))
      val () = if m >= 1 andalso n >= 1 then fill (1, 1) else ()
    in
      (H, M, m, n)
    end

  (* Traceback from (i, j) to (0, 0) building reversed aligned char lists. *)
  fun nwTraceback (M, av, bv, m, n) =
    let
      fun go (i, j, ra, rb) =
        if i = 0 andalso j = 0 then (ra, rb)
        else
          let val mv = Array2.sub (M, i, j) in
            case mv of
              0 => go (i - 1, j - 1,
                       Vector.sub (av, i - 1) :: ra,
                       Vector.sub (bv, j - 1) :: rb)
            | 1 => go (i - 1, j,
                       Vector.sub (av, i - 1) :: ra,
                       #"-" :: rb)
            | _ => go (i, j - 1,
                       #"-" :: ra,
                       Vector.sub (bv, j - 1) :: rb)
          end
      val (ra, rb) = go (m, n, [], [])
    in
      (String.implode ra, String.implode rb)
    end

  fun needlemanWunsch sc a b =
    let
      val av = explodeVec a
      val bv = explodeVec b
      val { match, mismatch, gap } = sc
      val (score, M) =
        if fitsInt (sc, Vector.length av, Vector.length bv) then
          let
            val (H, M, m, n) =
              nwMatrices { zero = 0, add = Int.+, gt = Int.> }
                (match, mismatch, gap) (av, bv)
          in
            (Array2.sub (H, m, n), M)
          end
        else
          (* Partial scores may overflow; only the final one has to fit. *)
          let
            val (H, M, m, n) =
              nwMatrices { zero = Int.toLarge 0, add = LargeInt.+, gt = LargeInt.> }
                (Int.toLarge match, Int.toLarge mismatch, Int.toLarge gap) (av, bv)
            val s = Array2.sub (H, m, n)
          in
            if LargeInt.abs s > Int.toLarge maxScore then raise ScoreRange
            else (Int.fromLarge s, M)
          end
      val (ra, rb) =
        nwTraceback (M, av, bv, Vector.length av, Vector.length bv)
    in
      { score = score, a = ra, b = rb }
    end

  (* ---- Smith-Waterman (local) ---- *)

  fun swMatrices ({ match, mismatch, gap } : scoring, av, bv) =
    let
      val m = Vector.length av
      val n = Vector.length bv
      val H = Array2.array (m + 1, n + 1, 0)
      val M = Array2.array (m + 1, n + 1, 3)  (* default move = stop *)
      (* Track the best cell (score, i, j) for the local maximum; ties keep the
         earliest in fill order (smallest i then j) for determinism. *)
      val bestScore = ref 0
      val bestI = ref 0
      val bestJ = ref 0
      (* Cells are 0 .. maxScore, so only a positive step can leave the range,
         and then the local optimum itself is out of range. *)
      fun add (h, s) =
        if s > 0 andalso h > maxScore - s then raise ScoreRange else h + s
      fun record (i, j, v, mv) =
        (Array2.update (H, i, j, v);
         Array2.update (M, i, j, mv);
         if v > !bestScore then
           (bestScore := v; bestI := i; bestJ := j)
         else ())
      (* Row 0 and column 0 are gap-only alignments. They floor at 0 (the
         default stop cells) unless gaps score positively. *)
      fun border (i, j, prev, mv) =
        if gap > 0 then record (i, j, add (prev, gap), mv) else ()
      fun cell (i, j) =
        let
          val s = if Vector.sub (av, i - 1) = Vector.sub (bv, j - 1)
                  then match else mismatch
          val diag = add (Array2.sub (H, i - 1, j - 1), s)
          val up   = add (Array2.sub (H, i - 1, j), gap)
          val left = add (Array2.sub (H, i, j - 1), gap)
          val (v0, mv0) = best3 Int.> (diag, up, left)
          (* Floor at zero; a non-positive optimum restarts (move = stop). *)
          val (v, mv) = if v0 > 0 then (v0, mv0) else (0, 3)
        in
          record (i, j, v, mv)
        end
      fun fill (i, j) =
        if i > m then ()
        else if j > n then fill (i + 1, 0)
        else
          ( if i = 0 then (if j = 0 then () else border (i, j, Array2.sub (H, i, j - 1), 2))
            else if j = 0 then border (i, j, Array2.sub (H, i - 1, j), 1)
            else cell (i, j)
          ; fill (i, j + 1) )
      val () = fill (0, 0)
    in
      (H, M, !bestScore, !bestI, !bestJ)
    end

  (* Local traceback: walk back from the best cell until a stop move (0-score
     cell). *)
  fun swTraceback (M, av, bv, si, sj) =
    let
      fun go (i, j, ra, rb) =
        let val mv = Array2.sub (M, i, j) in
          case mv of
            3 => (ra, rb)   (* stop: reached a restart cell *)
          | 0 => go (i - 1, j - 1,
                     Vector.sub (av, i - 1) :: ra,
                     Vector.sub (bv, j - 1) :: rb)
          | 1 => go (i - 1, j,
                     Vector.sub (av, i - 1) :: ra,
                     #"-" :: rb)
          | _ => go (i, j - 1,
                     #"-" :: ra,
                     Vector.sub (bv, j - 1) :: rb)
        end
      val (ra, rb) = go (si, sj, [], [])
    in
      (String.implode ra, String.implode rb)
    end

  fun smithWaterman sc a b =
    let
      val av = explodeVec a
      val bv = explodeVec b
      val (H, M, score, si, sj) = swMatrices (sc, av, bv)
      val (ra, rb) =
        if score = 0 then ("", "")
        else swTraceback (M, av, bv, si, sj)
    in
      { score = score, a = ra, b = rb }
    end
end
