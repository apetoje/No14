Numerical verifications and computations for the paper
"The cycle line and the major arcs of the Syracuse characteristic function"
(A. Petojevic, S. Tamura), revised version.
Repository: https://github.com/apetoje/No14 (archive programs.zip)

Numbering of theorems, tables and remarks refers to the revised version of the paper.
Statements with purely analytic proofs are not listed; only computer-assisted results, tables and numerical
observations are.

Requirements: Python 3.13 with NumPy 2.5 and SciPy 1.18; GCC 13.3 (C17) for phi_tables.c.
No other library is used. In particular the rigorous programs use only Python integers, the Python decimal module
and IEEE binary64 arithmetic with explicit error bounds.

Classification of the programs
  [exact]      exact integer or rational arithmetic
  [rigorous]   computation with explicit error bounds; final scalar comparisons with outward-rounded decimal intervals
  [float]      floating-point computation (binary64); exploratory, not an enclosure

Run times are for one core of an ordinary desktop processor.

======================================================================================================================

A. COMPUTER-ASSISTED PROOFS (Appendix A: Corollaries 3.19, 3.20, Proposition 11.11, Theorem 11.12(b),(c),
   Theorem 12.2, and the finite part of Corollary 12.8)
   
======================================================================================================================

Helper modules
  fixp.py                [rigorous] fixed-point complex numbers (a+ib)/S, S = 2^P; componentwise floor of products,
                         floor of half sums; phases e(-r/3^m) from floor(r S/3^m) with 14 tables of 256 entries
                         (8-bit blocks), a Taylor factor for the remaining bits, 64 guard bits, pi by Machin's formula;
                         phase error 77/S (enlarged to 80/S in the verifiers).  Module only.
  ivl.py                 [rigorous] outward-rounded interval arithmetic with the decimal module (directed rounding for
                         +,-,*,/; exp, ln, sqrt correctly rounded and widened by one ulp). Default 90 digits.
                         Also the constants x = log_2 3, beta*, theta*, sigma_c, rho as intervals.  Module only.
  rig.py                 [rigorous] decimal enclosures used by the supersolution and front programs: pi (Machin),
                         ln 2, x, exp, 2^z, cos/sin(2 pi z) by Taylor series with explicit remainder.  Module only.
  selftest_decimal.py    Independent check of the decimal exp and ln on 2500 random arguments.
                         Usage: python3 selftest_decimal.py

Corollary 3.19 (certificate at level 2) and Remark 3.21 / Appendix A (level 1)
  certificate_float.py   [float] power iteration h -> min over lifts of K h (Theorem 3.18); numerical candidates and
                         candidate ratios for m = 1, 2, 3, 4 (Remark 3.21: 0.790058, 0.877430, 0.941442, 0.969147;
                         h(2,1) = 0.7006, 0.5899, 0.5047, 0.4416). Saves cw_h_m{m}.npy.
                         Usage: python3 certificate_float.py m 60 400
  certificate_exact.py   [exact] h rounded to rationals with denominator 10^9, Lambda evaluated in exact rational
                         arithmetic with the exact class weights 2^{-r}/(1-2^{-P}).
                         m = 2: Lambda >= 0.877430475..., h(2,1) = 294942419/500000000 = 0.589884838;
                         m = 1: Lambda = 526044212/665830179 = 0.7900576...
                         Usage: python3 certificate_float.py 2 60 400 ; python3 certificate_exact.py 2
                         (the same with 1 in place of 2).  A few seconds.

Corollary 3.20 (certificate at level 5)
  certificate_level5.py  [float] numerical candidate h on S_5 (power iteration, pairs a+b <= 28). Saves cw_h_m5.npy.
                         Usage: python3 certificate_level5.py 5 60 600 28      (several minutes)
  certificate_level5_int.py
                         [exact] each entry of h rounded down to a multiple of 2^-30, pairs a, b >= 1 with a+b <= 28,
                         weights 3*2^{-a-b} multiplied by 2^58 (integer row sums); exact minimum over all 354294
                         lifted states:  275371255538883153/280149471419957248 > 0.9829440482 > 0.982944;
                         common downward rescaling to h(2,1) = 0.38432 leaves 0.059 <= h <= 1.
                         The integer array is included (cert5_int_H.npy); without cw_h_m5.npy it is verified directly.
                         Usage: python3 certificate_level5_int.py   (seconds)
  constants.py           [rigorous] the arithmetic in the proofs of Corollaries 3.19 and 3.20
                         (8(0.27154)^2 < 0.58988, 3(0.540811)^2 < 0.877430, 8(0.2191)^2 < 0.38432,
                         3(0.5724)^2 < 0.982944, the constants 0.14747 and 0.09608, the rates 0.6146854 and 0.5579172).

Proposition 11.11 (supersolutions H_1, H_2; sup |V~(z) - (-z)_+| <= 30.94)
  build_H4.py            [float] construction of H_1 (sup H_1 <= 15.8944). Writes H4_params.json, H4_nodes.npy
                         (both included). Usage: python3 build_H4.py 18000 0.02 0.15 8
  build_H5.py            [float] construction of H_2 (source G + G_1, sup H_2 <= 30.9366). Writes H5_params.json,
                         H5_nodes.npy (both included). Usage: python3 build_H5.py 18000 0.02 0.15 8
  verify_H1.py           [rigorous] H_1 >= G + K^T H_1 on [-40,5] (72003 subintervals; least margin 4.9379e-5 > 4.937e-5)
                         and on [-80,-40] (least margin 1.2288e-7 > 1.228e-7); the region (5,oo) is analytic.
                         Usage: python3 verify_H1.py   (about 1.5 min; creates gam_c_4096.npy, c = 3..8)
  verify_H2.py           [rigorous] the same for H_2 >= G + G_1 + K^T H_2 (margins 4.9379e-5 and 1.2288e-7).
                         Usage: python3 verify_H2.py   (about 5 min)
  tail_H_left.py         [rigorous] the half-line y <= -80 (Appendix A): Phi(80) + R80 < 7.768e-15 (H_1),
                         Phi(80) + Psi(80) + R80 < 7.805e-15 (H_2), B_H(m-1) > 0.02, 80d > 1, 80e > 1.
                         Usage: python3 tail_H_left.py   (seconds)

Theorem 11.12(b) (enclosure of the archimedean pairing P^B)
  rigorous_front.py      [rigorous] tilted front V^B_n (Lemma 9.6), n <= N+1 = 20001, 0 <= j <= J,
                         J = ceil((N+1)x + 10 sqrt((N+1)log(N+1))) + 80 = 36232, a <= 64, running absolute-error
                         arrays (omitted mass beta*^64, weights, phases, complex arithmetic) enlarged by 1.000001 at
                         every level; integer residues; own sine/cosine after reduction to |g| <= 1/8.
                         Writes front2_N20000.npz. Usage: python3 rigorous_front.py 20000   (about 6 min)
  enclosure_PB.py        [rigorous] |S_20000 - (-0.0163876698 - 0.0811119959 i)| <= 6e-9 (computed: 5.28e-9);
                         the two finite weighted sums of Lemma 11.10(b) with H_1: <= 0.015035608; right tail beyond J
                         (t = 0.1, sup H_1 <= 15.8944, n = N, N+1): <= 4.367e-152; radius about the rounded centre
                         -0.01639 - 0.08111 i below 0.015038682, |P^B| > 0.0677152.
                         Usage: python3 enclosure_PB.py 20000   (needs front2_N20000.npz, H4_params.json, H4_nodes.npy)

Theorem 11.12(c) (explicit constants)
  explicit_constant.py   [rigorous, 70-digit intervals] the bound T_n of Appendix A for every 226 <= n <= 20000:
                         max T_n < 0.033783523 (at n = 226) < 0.03385 <= |P^B|/2; T_225 in (0.03401252690, 0.03401252692);
                         the continuous majorant E(20000) < 4.462e-5; checks r0/(1-r0)^2 < v = 3.970 and A^2 > 16v.
                         Usage: python3 explicit_constant.py 20000   (about 15 s)
  constants.py           [rigorous] theta* 7.97 < 2.42, t_226 > 278, (2t+1)(t+30.94) <= 2.23 t^2 (t >= 278),
                         0.0338/(2.23*7.97^2) > 2.3e-4.

Theorem 12.2 and Corollary 12.8 (central coefficients, line function, pairing at level 400)
  central_int.py         [rigorous] central coefficients phi_m(1), 1 <= m <= 1200, by Lemma 12.1(a) with P = 1184,
                         L = 8N+400 = 10000; at every level the value at t = L-1 is replaced by 0 with radius 1;
                         error radii propagated as nonnegative INTEGERS in units 1/S:
                         R_g = R + 82 + ceil(80R/S), R_new = ceil((R_g + R')/2) + 1.
                         Writes central_int_1200.txt (m, a, b, R). Usage: python3 central_int.py 1200 1184 10000
                         central_int_1200.txt   (about 25-35 min; the output file is included)
  central_bounds.py      [rigorous, 90-digit intervals] Theorem 12.2(a): phi_m(1) != 0 and relative radius < 2^-152 for
                         every m <= 1200; max e^{0.55m}|phi_m(1)| enclosed near 11.364721920 <= 11.366 and
                         max e^{0.545m}|phi_m(1)| near 5.903314595 <= 5.904, both maximizing levels certified to be
                         m = 131; max_{600<=m<=1200} e^{sigma_c m}|phi_m(1)| < 3.794022e-6 at m = 639.
                         Theorem 12.2(c): E_{400,1200} < 1.056266391 < 1.06.
                         Corollary 12.8: K_1200 < 2.553 and |P_infty| > 373.59 - 1.06 - 2.553*145 > 2.34 under the
                         stated tail hypothesis; the admissible constants after Corollary 12.8 (C0 = 2.4e4 for
                         sigma = 0.55: tail < 142.70; C0 = 37 for sigma = 0.545: tail < 144.09).
                         Usage: python3 central_bounds.py central_int_1200.txt 1184   (seconds)
  line_int.py            [rigorous] line function psi_n(j) = phi_n(2^j) (Lemma 12.1(d)) on 0 <= j <= J,
                         J = floor(Nx + 12 sqrt(N) + 62), from the certified central values converted to P bits, with
                         the same integer radius rules.
                         Theorem 12.2(b) (N = 1200, P = 352): the largest certified lower bound of |psi_n(j)| over
                         0 <= j <= floor(nx + 12 sqrt(n) + 59), times n^{3/2} e^{rho n}, exceeds 0.6099814 (minimum at
                         n = 1; the value at n = 1 is e^rho/sqrt 3 = 0.6099814869...) and exceeds 3.8660397 for
                         100 <= n <= 1200 (minimum at n = 101); hence M_1200 >= e^{-75.26} (the program also prints the
                         direct certified bound at n = 1200, ln M_1200 >= -74.30).
                         Theorem 12.2(c) (N = 420, P = 512, level 400): |S_400 - (393.62484097 + 318.85857240 i)| < 4.0e-9,
                         sum_{j>=1}|V_400(j)| < 4.297851212 (tail j > J < 2.0e-35), hence |P_400| > 373.59.
                         Usage: python3 line_int.py central_int_1200.txt 1184 1200 352 lower
                                python3 line_int.py central_int_1200.txt 1184 420 512 pairing

======================================================================================================================

B. SCALAR CONSTANTS STATED IN THE TEXT

======================================================================================================================

  constants.py           [rigorous, 50-digit intervals] eta, rho_{2,3}, theta*_{2,3} (Theorem 4.1); rho_{3,4},
                         rho_{4,5} (Section 13); sigma_c, (1/2) ln 3 (Section 5); theta_M (Proposition 5.5);
                         sigma_c/((1/2)ln 3) = 0.9761542642 (Remark 5.8); log_2 3 - 1 - 1/sqrt 3 and
                         kappa_{2,3}, kappa_{3,4}, kappa_{4,5} (Remark 5.9); lambda(1/2) and the bound for E Y^{1/2}
                         (Proposition 7.1(c)); 1/ln(27/16) = 1.9111391257 (Proposition 7.2); r(0.1), r(0.3) and
                         r(sigma_c) = rho (Remark 10.8); Q_2(3), 1 - delta, b = 2x - 2 (Lemma 10.2); the scale 1.58e4
                         (Section 9); and the arithmetic quoted in Corollaries 3.19, 3.20 and Theorems 11.12(c), 12.2(b).
                         Usage: python3 constants.py

======================================================================================================================

C. NUMERICAL OBSERVATIONS AND TABLES (floating point unless marked)

======================================================================================================================

Helper modules
  syracuse_law.py        exact law of X_n mod 3^n (a <= 70)
  psi_tables.py          tables phi_n(2^k) on all units for n <= 15 (seed at level 15 of the window programs)
  law_seed.py            independent seed: law of X_n by the affine recursion with a <= 80 and the discrete Fourier
                         transform with the sign convention of Section 2 (seed at level 8)

Section 3
  collisions_general.py  remark after Corollary 3.4 ((3,4,{1}): the formula would give 1/sqrt 3, while M_1 = 1/2);
                         paragraph after Proposition 3.5 (Q_n in [0.62,0.86] for (3,4,{1,2}), n <= 6, and in
                         [0.47,0.54] for (4,5,{1,2,3}), n <= 5); paragraph after Conjecture 3.7 (R_n/gamma^n =
                         0.1391,...,0.1402 for (3,4,{1}); 0.0379 for (4,5,{1}); R_n for (3,5,{1,2}), (4,5,{1,2}),
                         (3,5,{1})).  Usage: python3 collisions_general.py 3 4 1 8   (p q digits nmax)
  resonance.py           Table 1 (n = 15) and T_17(1) = 0.73001 (paragraph after Conjecture 3.14).
  full_tables_energy.py  Table 2 (Q_n, Q_17 = 0.47182; Q_1 = 2/3, Q_2 = 10/21; Q_6 = 0.466168761 > Q_7 = 0.4654914298);
                         energy ratios E_n/E_{n-1} = 0.704, ..., 0.786 for n = 11, ..., 17 (Section 13).
                         Usage: python3 full_tables_energy.py 17
  collisions_23.py       Table 2 (D_n(1)).
  atoms.py               remark after Proposition 3.15: for n <= 9 the largest atom is at -1, 2^n pi_n about 1.46.
                         Usage: python3 atoms.py 9
  cn_values.py           paragraph after Proposition 3.17: 3^n c_n = 0.2857, 0.1449, ..., 0.0469 (n = 2, 4, ..., 14).
                         Usage: python3 cn_values.py 14
  correlation_minima.py  Remark 3.21: minima of U_n over all states, n <= 10 (0.333, ..., 0.1903).
  certificate_float.py   Remark 3.21 (see Part A).

Section 8
  twisted_major_arcs.py  end of Section 8 ("Twisted major arcs"): the values at +-(3^{n-1} - 2^j) for n = 12, 15 and
                         the ratios max outside M_n(R) / M_n for R = 0, 1, 2 and n = 6, 10, 15.
  check_exact_law.py     Appendix A: agreement of the recursion tables with the exact law [17, Lemma 1.12], n <= 6.

Section 11 and Section 13 (archimedean part)
  wave_harmonic.py       Table 5, second row (approximation of the wave of Theorem 11.4 on the grid of step 1/64 in
                         [-160,30], N = 6000) and its peak near s = -6.78 (Section 13, remark after Corollary 13.7).
  archimedean_part.py    Section 13, "The archimedean part": n^{3/2} e^{rho n} b_n^win = 0.0241, ..., 0.0233 for
                         n = 1000, ..., 6000 (J = 9569), peak positions 6.96, ..., 6.78; e^{rho n} b_n^win = 1.65e-5 at
                         n = 150.  Usage: python3 archimedean_part.py 6000
  pairing_B.py           Section 13: |S_N| = 0.1039, 0.0964, 0.0916, 0.0883, 0.0860 (N = 200, ..., 3200).
                         Usage: python3 pairing_B.py 3200   (|S_20000| = 0.08275 from rigorous_front.py)
  window_major_arcs.py   the comparison value e^{rho n} M_n^win = 2.28e-3 at n = 150 (Section 13).

Section 12
  lltest.py              Remark 12.12: n^{3/2} e^{rho n} max |B_n| = 0.02411, 0.02336, 0.02325 (n = 1000, 5000, 10000);
                         reads central_int_1200.txt. Usage: python3 lltest.py 10000 1000
  lltest_S.py            Remark 12.12: ratios of individual injected fronts and of the approximate pairings.
                         Usage: python3 lltest_S.py 10000 1000

Section 13 (computation and conjectures)
  phi_tables.c           Remark 13.1 and Appendix A: tables over all units for n <= 18.
                         Compile: gcc -O2 -o phi_tables phi_tables.c -lm ; run: ./phi_tables 18
  window_major_arcs.py   Table 3 (M_n^win and nx - k_n^win for n <= 150) and the seven-digit agreement quoted in
                         Appendix A (M_30^win, M_100^win, M_150^win).  Usage: python3 window_major_arcs.py 150
  window_large_n.py      Table 4, run 1 (seed at level 15, initial left endpoint floor(15x) - 400); full-system row of
                         Table 6 (N = 50000). Saves window5_out.npy.  Usage: python3 window_large_n.py 50000 (long run)
  window_large_n_seed8.py  Table 4, run 2 (independent law/FFT seed at level 8, initial left endpoint -900, same final
                         right endpoint). Saves window_seed8_out.npy.  Usage: python3 window_large_n_seed8.py 50000
  peak_stats.py          Table 4 (both runs and their relative difference), the full-system row of Table 6, the
                         peak-shift interval [6.266, 7.293] with mean 6.791 for 1000 <= n <= 50000 (outward rounding of
                         the computed [6.26626, 7.29210]), the range [0.176, 0.421] of n g_n^win (computed [0.17665, 0.42053]) for 100 <= n <= 50000 (minimum near n = 5100, maximum near
                         n = 40000) and the finite-scale exponents over octaves (0.36 to 1.40).
                         Usage: python3 peak_stats.py   (after the two runs above)
  window_profile.py      Table 5, first row (|G_20000(j)|/max at s = j - nx).
  window_reservoir_cut.py  Table 6, second row: (N, CUT, NCUT) = (30000, 120, 600), the entries with s < -120 set to
                         zero once at n = 600. Saves cut1_120_600.npy.
                         Usage: python3 window_reservoir_cut.py 30000 120 600   (about 10 min)
  table6_cut.py          prints the second row of Table 6 from cut1_120_600.npy.  Usage: python3 table6_cut.py
  window_tilted_profile.py  Section 13: the distant reservoir of |V_n| near s = -230 (about 10^{-1.5}).
  general_pq_window.py   Table 7 and the peak shift interval [4.06, 5.08] for (3,4), 1000 <= n <= 12000, with initial
                         left parameter -300. Saves gen_3_4_-300_1.npy, gen_4_5_-300_1.npy.
                         Usage: python3 general_pq_window.py 3 4 10 12000 -300 ; python3 general_pq_window.py 4 5 8 12000 -300
  table7.py              prints Table 7 (n^{3/2} g_n and the finite-scale exponents) and the peak-shift interval for (3,4).
                         Usage: python3 table7.py
  quartic_energy.py      ratios E^(4)_n/E^(4)_{n-1} = 0.412, 0.452, 0.479, 0.533 (n = 6, 10, 12, 15) after
                         Proposition 13.4, and M_n^4 <= E^(4)_n <= Q_n M_n^2 for n <= 15.  Usage: python3 quartic_energy.py
  conjecture_H_check.py  Table 8 with the seed at level 15 (window [-3000, 8]).  Usage: python3 conjecture_H_check.py 400 -3000
  conjecture_H_seed8.py  Table 8 with the independent direct-law seed at level 8 (a <= 80) and the windows with initial
                         left endpoints -3000 and -2500 (both reproduce all displayed entries); least-squares decay
                         rates 0.55915 (maximum) and 0.56074 (root mean square) over 100 <= m <= 400; the caption of
                         Table 8 (3^{m/2}|phi_m(1)| for m = 21, 51, 101, 151, 300); max_{150<=m<=300} e^{sigma_c m}
                         |phi_m(1)| = 0.023394 at m = 189.
                         Usage: python3 conjecture_H_seed8.py 400 -3000 ; python3 conjecture_H_seed8.py 400 -2500
  central_values.py      caption of Table 8 with the level-15 seed.  Usage: python3 central_values.py 300 -3000

======================================================================================================================

D. DATA FILES

======================================================================================================================
 
  H4_params.json, H4_nodes.npy, H5_params.json, H5_nodes.npy   supersolutions H_1, H_2 (Proposition 11.11)
  central_int_1200.txt   output of central_int.py (integer enclosures of phi_m(1), m <= 1200, P = 1184)
  cert5_int_H.npy        integer certificate array of Corollary 3.20 (entries in units 2^-30)
  outputs/               recorded outputs of the runs of the rigorous programs and of the revised tables
