# Sha(389a1)[p] = 0 for every prime p <= 54,581 and every supersingular p < 100,000

Released 18 December 2026. Live page: https://quantavane.com/results/new/sha-389a1-p-up-to-54581/

## Certified statement

Sha(389a1/Q)[p^oo] = 0 for every prime p <= 54,581 (16,231 included) and for every supersingular prime p < 100,000 (above 54,581:
58,631, 61,751, 62,801, 65,003, 66,571, 66,851, 75,431, 79,979, 88,651, 90,227, 94,343); for p = 2 and the good ordinary
p < 48,859 other than 16,231 this is Stein-Wuthrich 2013 Thm 12.3, every other prime has two independently written programs;
computer-assisted, internal referees, not peer reviewed; finiteness of Sha(389a1) is not shown.

Here 389a1 is the elliptic curve y^2 + y = x^3 + x^2 - 2x of conductor 389 and rank 2.

## Credit

For p = 2 and the good ordinary primes p < 48,859 other than 16,231, the statement is Stein and Wuthrich 2013, Theorem 12.3
(W. Stein and C. Wuthrich, "Algorithms for the arithmetic of elliptic curves using Iwasawa theory", Math. Comp. 2013). Nothing
here replaces their result at those primes. The rest of the range uses their method with the programs below.

## What is covered, and where the evidence is

1. p <= 48,859 except 16,231: claim `full/claims/2026-12-16-b2-8-sha389-all-p-to-48859.md`; referee report `full/REFEREE_B27.md`
   (the report `REFEREE_B28.md` is not published, see "Left out"; `full/REFEREE_B213.md` cites it).
   Primes: 2 (Stein-Wuthrich), 5,004 ordinary primes below 48,859 (Stein-Wuthrich Thm 12.3), 389, 17 odd supersingular primes
   (two programs), and 48,859 itself.
2. 48,869 to 54,581 (ordinary) and the 11 supersingular primes in (48,859, 100,000): tally rules
   `full/claims/2026-12-16-b2-13-tally-rules.md` with referee reports `full/REFEREE_B213.md`, `REFEREE_B210.md` (ordinary
   programs), `REFEREE_B212.md` (supersingular programs). Run of 18 December 2026 (13:36-13:37 +04):
   `full/runs/b214_20261218/tally.log` and `certified_primes.txt`. Records of the two supersingular and ordinary runs are in
   `full/runs/ss2_20261216/ss2_main/` and `full/runs/b210_20261216/fastq_main/`.
3. p = 16,231 (a_p = 128, the one prime below 48,859 outside Stein-Wuthrich's list): two independently written programs,
   `k35/k35_ps1.c` (criterion of `claims/2026-12-17-k35-*.md`) and `k36/k36_hc.c` (Hecke-coset program, `claims/2026-12-17-k36-*.md`),
   referee reports `REFEREE_K35.md`, `REFEREE_K36.md`, verdict script `k36/final_16231.zsh`, logs in `k36/runs/` and `k35/runs/ps1_16231/`.
   Both Manin-symbol checks: `checks/chk_k35_ms.py`, `checks/chk_k36_ms.py` with logs (the `_red.log` files are the planted-error controls).
   Modular-symbol table used by both: `full/runs/sha389_20261125/sha389_A_table.txt`,
   sha256 `24456581e1b48b3c96114d00cb90ee096ab27f429bb7f9adbb318580468dbe0a`.

Lean: `full/lean/B28Data.lean` and `B28Cert.lean` check the bookkeeping of the table of primes up to 48,859 (log
`b28_lean.log`). Stein-Wuthrich, Kato, Kobayashi, Pollack and Perrin-Riou are not formalised.

## How to re-run

The scripts were written and run inside one working tree. In every file the original prefix of that tree is written `$BSD`
(set `BSD` to the folder that holds this README; the folder layout here is the original one, relative to it).

- Tally of all certification records: `python3 full/code/b214_tally.py` (prints `RESULT B214-TALLY ... VERDICT PASS`; the
  18 December output is `full/runs/b214_20261218/tally.log`). The tally also reads sources pinned by hash and the queue and
  table logs of earlier runs; those inputs are NOT all in this folder (see "Left out"), so a full re-run needs the original
  tree. The checkers `full/code/b214_ss2_check.py` (supersingular), `full/code/b210_fastq_check.py` (ordinary) and
  `full/code/b28_table.py` (table up to 48,859) are included and read the records in `full/runs/`.
- p = 16,231: `zsh $BSD/k36/kit_hc_16231.zsh` and `zsh $BSD/k35/kit_16231.zsh` start the two programs in parts; `zsh $BSD/k36/final_16231.zsh` reads the four part logs and prints one verdict
  (`final_16231.zsh selftest` runs it on synthetic lines). The logs of the run that was certified are in `k36/runs/` and `k35/runs/ps1_16231/`.
  `k36/k36_validate.zsh` builds and validates the programs. The C programs need only a C compiler.
- Table check: `python3 checks/chk_k36_ms.py full/runs/sha389_20261125/sha389_A_table.txt` and the same for `chk_k35_ms.py`;
  the `red` argument runs the planted-error control. Their requirements are named in the file headers.

## Left out

- `full/REFEREE_B28.md`: the report also discusses a draft email, so it is not published here; it is cited
  in `full/REFEREE_B213.md` and `full/claims/2026-12-16-b2-13-tally-rules.md`.
- Compiled binaries, the raw `part_*.bin` files of p = 16,231 (29 MB, regenerable by `kit_16231.zsh`) and tool state folders.
- Earlier-run inputs the tally pins (the queue files, the 16 December table log, `b210`/`b212` sources beyond the ones listed).
- Local absolute paths in scripts and notes are replaced by `$BSD`; nothing else was edited.

## Status

Computer-assisted. Internal referees only; not peer reviewed. This does not show that Sha(389a1) is finite, and it does not prove
any case of the Birch and Swinnerton-Dyer conjecture. Two independently written programs agree at every prime not covered by
Stein-Wuthrich 2013 Theorem 12.3.

Licence: CC BY 4.0 (see the top-level `LICENSE`).
