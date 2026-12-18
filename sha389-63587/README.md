# Sha(389a1)[p] = 0 for every prime p <= 63,587 and every supersingular p < 100,000

Released 18 December 2026. Live page: https://quantavane.com/results/new/sha-389a1-p-up-to-63587/
Supersedes `../sha389-54581/` (same day, every prime p <= 54,581).

## Certified statement

Sha(389a1/Q)[p^oo] = 0 for every prime p <= 63,587 (16,231 included) and for every supersingular prime p < 100,000 (above 63,587:
65,003, 66,571, 66,851, 75,431, 79,979, 88,651, 90,227, 94,343); for p = 2 and the good ordinary p < 48,859 other than 16,231
this is Stein-Wuthrich 2013 Thm 12.3, every other prime has two independently written programs; computer-assisted, internal
referee, not peer reviewed; finiteness of Sha(389a1) is not shown.

Here 389a1 is the elliptic curve y^2 + y = x^3 + x^2 - 2x of conductor 389 and rank 2.

## Credit

For p = 2 and the good ordinary primes p < 48,859 other than 16,231, the statement is Stein and Wuthrich 2013, Theorem 12.3
(W. Stein and C. Wuthrich, "Algorithms for the arithmetic of elliptic curves using Iwasawa theory", Math. Comp. 2013). Nothing
here replaces their result at those primes. The rest of the range uses their method with the programs below.

## What changed since 54,581

1. New primes 54,583 .. 63,587 (the 817 primes in that range; the three supersingular ones, 58,631, 61,751 and 62,801, were
   already covered in the 54,581 release by the supersingular program). Each ordinary prime was run by the same two pinned
   modular-symbol programs H and G (sources `full/code/b210_fast_H.c`, `b210_fast_G.c`, now included so the checker runs from
   this folder): H and G print the same T_0..T_3, exact sum 0, and T_2 != 0 mod p, so Theorem 1 of the 25 November certificate
   gives Sha[p^oo] = 0. Records: `full/runs/b210_20261216/fastq_main/` (main queue), `k53/fq54583/` (54,583) and
   `k53/fq_after/` (63,577 and up). The record snapshots are cut at 63,599, the last prime the referee checked.
2. Checker re-run over the three record folders (`full/code/b210_fastq_check.py`, planted-error controls run first):
   `RESULT B210-FASTQ records=1349 primes=1346 certified=1346 range=[48869, 63599] not_certified=[] unpinned=[]`
   (`checks/b210_union_rerun.log`; the certified list equals the referee's `ref_k53/ref_cert_new.txt` byte for byte).
   The checker reports a range, not gaps, so a separate gap check takes the union of the 54,581 tally list
   (`full/runs/b214_20261218/certified_primes.txt`), p = 16,231 and the checker's list and tests every prime up to 63,587:
   `RESULT REF-GAP X=63587 primes=6372 missing=[] count_missing=0` (`ref_k53/gap.py`, output `checks/gap_63587_rerun.log`).
3. Independent check by the referee at 12 sample primes (9 random primes in (54,581, 63,559] plus 54,583, 63,577, 63,587):
   own program `ref_k53/refT.c` (continued fractions, own Manin-symbol table from PARI, own Fermat quotients) reproduces T_0..T_3
   at all 12: `RESULT REF-CMP lines=12 match=12 mismatch=0` (`ref_k53/refT_sample.out`, `ref_k53/run_sample.log`).
4. A regulator-Wieferich prime: at p = 32,667,367 the mod-p shadow D(p) of the p-adic regulator vanishes, so the level-p^2
   certificate used here is blind there by necessity (as at 16,231). Found by the census program `k53/k53_eds.c` +
   `k53/k53_factory.py` (log `k53/out/census.log`), confirmed by a second program (`k53/k53_Bp.py`) and by the referee's own
   `ref_k53/refD.py`: on [7, 1.0262e8] the only D-zeros are 16,231 and 32,667,367 (5,902,825 ordinary non-anomalous primes
   tested; logs `ref_k53/census_*.log`, `ref_k53/scan.log`). This is data, not a theorem; it says the method cannot reach every
   prime without a new idea at such primes.

Claim: `claims/2026-12-18-k53-sha389-uniformity-wall-record-63559.md` (file name kept; its statement is p <= 63,587).
Referee report: `REFEREE_K46_K47_K53.md` (claim A, ACCEPT WITH FIXES; fixes applied in the claim). Everything listed in
`../sha389-54581/` (claims, referee reports, the 16,231 programs, the Lean bookkeeping up to 48,859) is repeated here unchanged.

## How to re-run

Set `BSD` to the folder that holds this README (local paths in scripts and logs are written `$BSD`).
- Checker: `python3 full/code/b210_fastq_check.py full/runs/b210_20261216/fastq_main k53/fq54583 k53/fq_after --write out.txt`
  (needs numpy; prints the RESULT line above).
- Gap check: `cd ref_k53 && python3 gap.py 63587` (needs cypari2).
- Referee sample: `cc -O3 -o refT ref_k53/refT.c` and `zsh ref_k53/run_sample.zsh`; D-census: `zsh ref_k53/run_census.zsh`.
- Recompute one prime: `zsh k53/fq_k53.zsh k53/q54583.txt k53/fq54583` (about 2 minutes; same pinned sources as the main queue,
  only the disk gate differs).
- Everything about p <= 54,581 and p = 16,231: see `../sha389-54581/README.md`; the same files are in this folder.

## Left out

- `full/REFEREE_B28.md` (also discusses a draft email), compiled binaries, temporary files, tool state folders, the raw
  `part_*.bin` files of p = 16,231, and earlier-run inputs the 54,581 tally pins (as in the 54,581 release).

## Status

Computer-assisted. Internal referee only; not peer reviewed. This does not show that Sha(389a1) is finite, and it does not prove
any case of the Birch and Swinnerton-Dyer conjecture.

Licence: CC BY 4.0 (see the top-level `LICENSE`).
