# algo-lights-out-kin

[![make.fun competition](https://make.fun/badge/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765.svg)](https://make.fun/competitions/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765)
[![make.fun rank](https://make.fun/badge/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765/Past-Tang/algo-lights-out-kin/rank.svg)](https://make.fun/competitions/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765)
[![make.fun reward](https://make.fun/badge/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765/Past-Tang/algo-lights-out-kin/reward.svg)](https://make.fun/competitions/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765)

Ultra-fast exact Python 3.13 solver for the make.fun competition [**Lights Out Puzzle Blitz: Fastest Exact Solver Wins**](https://make.fun/competitions/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765).

## Algorithm: Matrix-Free Chebyshev–Bézout Light-Chasing over GF(2)

Instead of forming an $(RC) \times (RC)$ linear system or running $C \times C$ Gaussian elimination per board, `main.py` solves every $R \times C$ board purely with word-level bit operations and degree-$\le C$ polynomials over $\mathbb{F}_2[s]$:

1. **Bit-packed zero-top light-chasing ($O(R)$ bitops):** Each row is stored as a $C$-bit integer. Chasing with $x_0 = 0$ via $p_{r+1} = b_r \oplus T_C(p_r) \oplus p_{r-1}$ yields the bottom residual $p_R$ in $R$ integer bit-operations (where $T_C(v) = v \oplus ((v \ll 1) \mathbin{\&} \text{mask}) \oplus (v \gg 1)$).
2. **Chebyshev–Bézout polynomial inversion in $\mathbb{F}_2[s]$ (cached per $(R, C)$):** Let $S_C = T_C \oplus I_C$ be the path-graph adjacency operator with characteristic polynomial $Q_C(s) = s Q_{C-1}(s) + Q_{C-2}(s)$, and let $F_R(s) = P_R(s+1)$ satisfy $F_{r+1}(s) = (s+1)F_r(s) + F_{r-1}(s)$. The homogeneous residual operator is $M_{R,C} = F_R(S_C)$. A single bit-packed Extended Euclidean Algorithm on $(Q_C(s), F_R(s))$ gives $H(s) F_R(s) \equiv g(s) \pmod{Q_C(s)}$ where $g = \gcd(F_R, Q_C)$ has degree $d = \text{nullity}(M_{R,C})$.
   - **Non-singular shapes ($d = 0$):** By Cayley–Hamilton ($Q_C(S_C) = 0$), the exact top row is $u = H(S_C)\, p_R$ in at most $C$ shift-XOR steps — zero matrices, zero elimination.
   - **Singular shapes ($d > 0$):** Setting the $d$ free top-row bits $u_0 = \dots = u_{d-1} = 0$ eliminates all boundary reflections in $g(S_C)\, u = H(S_C)\, p_R = w$ across rows $0 \dots C-1-d$, reducing the system to shift-invariant polynomial division $G^*(x)\,\tilde{u}(x) \equiv w(x) \pmod{x^{C-d}}$ where $G^*(x) = x^d g(x + x^{-1})$ and $u = \tilde{u} \ll d$.
3. **Final chase & narrow-width acceleration ($O(R)$ bitops):** Chasing once more from $x_0 = u$ produces all $R$ exact press rows. For narrow widths ($C \le 8$), toggle transition and binary formatting tables are built lazily on demand.
4. **Zero extra imports & low-overhead I/O:** Uses only preloaded `os` with raw `os.open` / `os.read` / `os.write` over `MAKEFUN_INPUT_DIR` (default `/input`) and `MAKEFUN_OUTPUT_DIR` (default `/output`).

## Verification & Local Benchmarks

- **Official `makefun grade-local --driver process`:** `100/100` across all 4 dev cases (`ex1-brief`, `ex2-brief`, `ex3-edges`, `p1-practice`), byte-identical deterministic regrade.
- **Independent brute-force & full-matrix GF(2) fuzz suite:** `4,878` boards tested across all `1,600` shapes ($1 \times 1$ through $40 \times 40$, including all `569` singular shapes, all-zero, Sutner all-one, explicit unsolvable safety, and beyond-$40$ boards up to $60 \times 60$): `0` mismatches.
- **Local Python 3.13 compute benchmark:**
  - 4 official dev cases: `1.15 ms` (**45.5x** faster than reference full bitset Gaussian elimination at `52.42 ms`; **10.8x** faster than symbolic light-chasing at `12.48 ms`).
  - 10 synthetic hidden-profile tests (`1,194` boards, $3 \times 3$ to $40 \times 40$): `14.27 ms` (**31.8x** faster than reference at `453.86 ms`; **9.5x** faster than symbolic light-chasing at `135.97 ms`).

## License

MIT — see [LICENSE](LICENSE).
