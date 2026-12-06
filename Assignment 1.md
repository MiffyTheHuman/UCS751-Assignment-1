Assignment 1
Name: Shrestha Bhowmick
Roll Number: 102303878

Question 1: Discrete-Event Simulation of a Single-Server Queue

Clock starts at t = 0 (Customer 1 arrives). Arrival time = cumulative sum of inter-arrival times.
Service start = max(arrival, previous service end). Idle time = service start − previous service end (when positive).

(a) Hand-simulation table

| Cust | IAT | Service | Arrival | Service Start | Service End | Wait in Queue | Time in System | Server Idle |
|---|---|---|---|---|---|---|---|---|
| 1 | — | 4 | 0 | 0 | 4 | 0 | 4 | 0 |
| 2 | 3 | 5 | 3 | 4 | 9 | 1 | 6 | 0 |
| 3 | 2 | 3 | 5 | 9 | 12 | 4 | 7 | 0 |
| 4 | 5 | 2 | 10 | 12 | 14 | 2 | 4 | 0 |
| 5 | 1 | 6 | 11 | 14 | 20 | 3 | 9 | 0 |
| 6 | 4 | 3 | 15 | 20 | 23 | 5 | 8 | 0 |
| 7 | 6 | 4 | 21 | 23 | 27 | 2 | 6 | 0 |
| 8 | 2 | 3 | 23 | 27 | 30 | 4 | 7 | 0 |
| Total | | 30 | | | | 21 | 51 | 0 |

(b) Performance measures

- Average waiting time in queue = 21 / 8 = 2.625 min
- P(arriving customer waits) = 7 / 8 = 0.875 (every customer except #1)
- Average time in system = 51 / 8 = 6.375 min
- Server utilisation ρ = total busy time / total run time = 30 / 30 = 1.00 (100%)
  (The server never idles; the queue is saturated for this sample.)

(c) Why queue length must be a time-weighted area

The number in queue Q(t) is a piecewise-constant function of continuous time that only changes at events, and events are not evenly spaced. A simple average of the queue length observed at event instants gives a long gap and a short gap the same weight, which biases the estimate. The correct estimator is

L̂q = (1/T) ∫₀ᵀ Q(t) dt = Σ Qᵢ · (tᵢ₊₁ − tᵢ) / T

so each queue length is weighted by how long it persisted. Example: if Q = 5 for 1 minute and Q = 0 for 9 minutes, the event average is 2.5 but the true time-average is 0.5.

Question 2: Linear Congruential Generators and Statistical Testing

X(n+1) = (9·X(n) + 5) mod 16, X(0) = 3. So a = 9, c = 5, m = 16.

(a) Hull–Dobell theorem (full period m = 16)

1. gcd(c, m) = 1: gcd(5, 16) = 1 ✓
2. a − 1 divisible by every prime factor of m: only prime factor of 16 is 2; a − 1 = 8 is divisible by 2 ✓
3. a − 1 divisible by 4 if 4 divides m: 4 | 16 and 4 | 8 ✓

All three conditions hold, so the generator has full period 16.

(b) First 8 random numbers (R = X / 16)

| n | X(n) | R(n) |
|---|---|---|
| 1 | 0 | 0.0000 |
| 2 | 5 | 0.3125 |
| 3 | 2 | 0.1250 |
| 4 | 7 | 0.4375 |
| 5 | 4 | 0.2500 |
| 6 | 9 | 0.5625 |
| 7 | 6 | 0.3750 |
| 8 | 11 | 0.6875 |

(Working: 9·3+5 = 32 → 0; 9·0+5 = 5; 9·5+5 = 50 → 2; 9·2+5 = 23 → 7; 9·7+5 = 68 → 4; 9·4+5 = 41 → 9; 9·9+5 = 86 → 6; 9·6+5 = 59 → 11.)

(c) Kolmogorov–Smirnov test (N = 5, α = 0.05)

H₀: R(1)…R(5) are Uniform(0,1). H₁: they are not.

Sorted: 0.0000, 0.1250, 0.2500, 0.3125, 0.4375

| i | R(i) | i/N | i/N − R(i) | R(i) − (i−1)/N |
|---|---|---|---|---|
| 1 | 0.0000 | 0.2 | 0.2000 | 0.0000 |
| 2 | 0.1250 | 0.4 | 0.2750 | −0.0750 |
| 3 | 0.2500 | 0.6 | 0.3500 | −0.1500 |
| 4 | 0.3125 | 0.8 | 0.4875 | −0.2875 |
| 5 | 0.4375 | 1.0 | 0.5625 | −0.3625 |

D⁺ = 0.5625, D⁻ = 0 → D = 0.5625

Critical value D(0.05, 5) = 0.565. Since 0.5625 < 0.565, we fail to reject H₀. (It passes only barely, and the sample is far too small to be convincing: all five values lie in [0, 0.44], none above 0.5.)

(d) Passing 1-D tests but failing in multi-D; RANDU

Chi-square and KS tests look only at the marginal distribution of single values. They cannot see correlation between consecutive outputs. Simulations that draw tuples (x, y, z) use consecutive numbers as coordinates, so a generator can be perfectly uniform in 1-D yet have all its points lie on a few hyperplanes in higher dimensions (the lattice structure of LCGs).

RANDU (X(n+1) = 65539·X(n) mod 2³¹) is the classic case. Because 65539 = 2¹⁶ + 3, it satisfies X(n+2) = 6·X(n+1) − 9·X(n) (mod 2³¹), so all consecutive triples fall on only 15 parallel planes in the unit cube. It passes 1-D uniformity yet badly corrupts 3-D Monte Carlo results.

Question 3: Non-Uniform Random Variate Generation

U = {0.20, 0.75, 0.40, 0.85, 0.15}

(a) Inverse transform — Exponential, mean 5 (λ = 0.2)

CDF: F(x) = 1 − e^(−λx). Setting U = F(X) and solving: X = −(1/λ) ln(1 − U) = −5 ln(1 − U).
(Since 1 − U is also Uniform(0,1), −5 ln U is equivalent.)

| i | U | X = −5 ln(1 − U) |
|---|---|---|
| 1 | 0.20 | 1.116 min |
| 2 | 0.75 | 6.931 min |
| 3 | 0.40 | 2.554 min |

(b) Composition method

Mixture: with probability 0.65 → Uniform[2, 6]; with probability 0.35 → Exponential(mean 10).

- U(4) = 0.85 selects the component: 0.85 > 0.65, so the complex (exponential) branch is chosen.
- U(5) = 0.15 generates the variate: X = −10 ln(1 − 0.15) = 1.625 min

(Had the standard branch been chosen, X = 2 + 4U.)

(c) Acceptance–rejection for f(x) = 3x² on [0, 1], g(x) = 1

Need c ≥ f(x)/g(x) = 3x² for all x. Maximum is at x = 1, so the tightest constant is c = 3.

Algorithm:
1. Generate U₁ ~ U(0,1) (proposal Y = U₁).
2. Generate U₂ ~ U(0,1).
3. If U₂ ≤ f(Y)/(c·g(Y)) = Y², accept X = Y; otherwise go to step 1.

Acceptance probability = 1/c = 1/3, so the expected number of trials per accepted variate is c = 3, and each trial uses 2 uniforms → expected uniforms per accepted variate = 2c = 6.

(Note: the inverse transform X = U^(1/3) is far cheaper here — 1 uniform — but the question asks for A-R.)

Question 4: Petri Nets and Cellular Automata

(a) Mutual exclusion Petri net

Places: P = {idleA, csA, idleB, csB, mutex}
Transitions: T = {enterA, exitA, enterB, exitB}
Flow relation F:
idleA → enterA, mutex → enterA, enterA → csA, csA → exitA, exitA → idleA, exitA → mutex;
idleB → enterB, mutex → enterB, enterB → csB, csB → exitB, exitB → idleB, exitB → mutex.
Weights W: W(f) = 1 for every arc in F.
Initial marking M₀ (order idleA, csA, idleB, csB, mutex) = (1, 0, 1, 0, 1).

Incidence matrix A (rows = places, columns = transitions; A = post − pre):

| | enterA | exitA | enterB | exitB |
|---|---|---|---|---|
| idleA | −1 | +1 | 0 | 0 |
| csA | +1 | −1 | 0 | 0 |
| idleB | 0 | 0 | −1 | +1 |
| csB | 0 | 0 | +1 | −1 |
| mutex | −1 | +1 | −1 | +1 |

Place invariant: take y = (0, 1, 0, 1, 1)ᵀ. Then yᵀA = 0 for every column (e.g. enterA: 1 − 1 = 0; exitA: −1 + 1 = 0; same for B), so yᵀM = yᵀM₀ for every reachable marking M. Here yᵀM₀ = 0 + 0 + 1 = 1, hence for all reachable M:

M(csA) + M(csB) + M(mutex) = 1

All markings are non-negative integers, so M(csA) + M(csB) ≤ 1. Both critical sections can therefore never be marked at the same time — mutual exclusion holds.

(b) State-space explosion: Petri nets vs DFAs

A DFA modelling n concurrent processes must represent the global state explicitly: if each process has k local states the product automaton has kⁿ states, and every interleaving of independent actions is a separate transition. A Petri net represents each process by its own places and transitions, so the model has only n·k places (linear growth), and concurrency is expressed structurally (independent transitions simply fire in any order) instead of being enumerated. The model stays compact and readable; the reachability graph can still be large, but it need not be built to reason about the net (e.g. place invariants and structural analysis work on the incidence matrix).

(c) Rule 90, 9 cells, periodic boundary

Cells indexed 0–8, s(i, t+1) = s(i−1, t) XOR s(i+1, t).

| t | Configuration |
|---|---|
| 0 | 0 0 0 0 1 0 0 0 0 |
| 1 | 0 0 0 1 0 1 0 0 0 |
| 2 | 0 0 1 0 0 0 1 0 0 |
| 3 | 0 1 0 1 0 1 0 1 0 |

(The pattern is the start of a Sierpiński triangle.)

Why double-buffering? CA updates are synchronous: every cell at t + 1 must be computed from the *old* configuration at t. If the update is done in place, then when cell i is computed its left neighbour i−1 has already been overwritten with its t+1 value, so the result mixes two generations and is wrong. Using two arrays (read from `old`, write to `new`, then swap) guarantees every cell sees the same consistent time-t snapshot.

Question 5: Experiment Design, PERT and Variance Reduction

(a) Run length and precision

Required n ≥ (z · s / h)² = (1.96 × 620 / 80)² = (15.19)² ≈ 230.7 → n = 231 runs (so about 191 more runs beyond the pilot 40).

Square-root law: the half-width h = z·s/√n shrinks proportional to 1/√n. To halve the error you need 4× the runs; to gain one more decimal digit of accuracy (10× smaller error) you need 100× the runs. Precision is therefore expensive, which motivates variance reduction.

(b) Terminating vs steady-state; Replication–Deletion vs Batch Means

- Terminating simulation: has a natural end event and fixed initial conditions (e.g. a bank open 9–5); results depend on the initial state, so replications are started identically.
- Steady-state simulation: interested in long-run behaviour independent of initial conditions (e.g. a continuously running factory); the initialisation bias from the empty-and-idle start must be removed.

Replication–Deletion: make R independent replications, delete the first d observations (warm-up) from each, compute each replication's mean of the rest, and build a t-confidence interval from the R independent means.
Batch Means: make one long run, delete the warm-up once, split the remainder into k contiguous batches, and build a t-interval from the k batch means (treated as approximately independent).

Key trade-off: Replication–Deletion gives truly independent observations but wastes d observations in every replication (cost R·d). Batch Means wastes the warm-up only once, but the batches are correlated unless they are long enough, so the confidence interval may be too narrow if batches are too short.

(c) PERT merge-event bias, and Common Random Numbers

Merge-event bias: at a node where several paths merge, the true event time is the maximum of the incoming path times. Classical PERT uses expected durations and follows only the critical (longest expected) path, but E[max(X, Y)] ≥ max(E[X], E[Y]) (Jensen). PERT therefore systematically underestimates expected project duration, and the bias worsens with more near-critical parallel paths. Monte Carlo samples every activity duration in each run, computes the actual max at each merge node, and averages over many runs, so the expectation of the max is estimated directly and the bias is eliminated (and the full distribution of completion time and criticality indices come for free).

CRN with dedicated, synchronised streams: to compare two (s, S) policies, Common Random Numbers feed both with the same random inputs so that Cov(X₁, X₂) > 0 and Var(X₁ − X₂) = Var X₁ + Var X₂ − 2Cov(X₁, X₂) is smaller. This only works if the k-th demand (or lead time) draw in policy 1 is the same random number as the k-th in policy 2. The policies place orders at different times, and if they share one stream, a different number of lead-time draws would shift the demand draws, so the policies see different demand sequences and the induced correlation is lost. Giving each source of randomness (demand, lead time) its own dedicated stream, reset to the same seed for each policy, keeps the draws synchronised.
