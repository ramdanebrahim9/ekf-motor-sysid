# EKF Timing Profiling Log

Raw timing measurements captured on the STM32H755ZI using the DWT cycle counter, during the incremental optimization of the EKF `predict` and `correct` steps.

Each run logs several consecutive calls. The first sample (`idx 0` or `idx 1`) is consistently inflated by cache and branch-prediction warm-up effects, so the **steady-state value** (the stable reading from `idx 2` onward) is what matters and is reported below.

Tick-to-time conversion depends on the core clock used for that run:
- **400 MHz** → 2.5 ns/tick (most runs)
- **480 MHz** → ~2.08 ns/tick (one experimental run, see notes)

## Summary

| Stage | Description | Steady-state time | Notes |
|---|---|---|---|
| Predict only | EKF predict step alone, no correction, unoptimized | **~6 µs** | Baseline cost of a single ODE/Jacobian evaluation |
| Predict + correct (baseline) | Full predict+correct cycle, both unoptimized | **~25–26 µs** | Predict adds ~19–20 µs on top of the baseline above |
| Predict, optimized | Predict step optimized (hardcoded scalar covariance equations, sparse Jacobian exploitation) | **~13 µs** | Roughly halves the predict cost |
| Correct, unoptimized | Correction step re-added, unoptimized | **~49 µs** | |
| Correct, H refactor (partial) | Correction step partially optimized via refactor of the H-matrix handling | **~37 µs** | |
| Correct, H refactor + S⁻¹ swap | Same refactor, with the order of the S-inverse computation swapped | **~41 µs** | Regression vs. the previous step — this change was reverted |
| Correct, H refactor (final form) | H refactor kept, S⁻¹ computation kept in its original form | **~27 µs** | Best correction-only result |
| Full EKF @ 480 MHz | Predict + correct combined, core clocked at 480 MHz | **~24 µs** | Unstable — board booted successfully only once at this clock. The STM32H755ZI requires SMPS/VOS power-configuration changes to run reliably at 480 MHz; without them it hangs on cold boot |
| + fast tanh/exp approximations | Fast approximations for `tanh` and `exp` added on top of all previous optimizations | **~20 µs** | Final optimized result |

## Raw data

<details open>
<summary>Predict only, no correction (unoptimized)</summary>

```
idx     ticks    ns      us
0       0        0       0
1       3025     7562    7
2       2553     6382    6
3       2545     6362    6
4       2553     6382    6
5       2513     6282    6
6       2545     6362    6
```
</details>

<details open>
<summary>Predict + correct, both unoptimized</summary>

```
idx     ticks    ns      us
0       0        0       0
1       11256    28140   28
2       10390    25975   25
3       10422    26055   26
4       10378    25945   25
5       10368    25920   25
6       10418    26045   26
```
</details>

<details open>
<summary>Predict optimized</summary>

```
idx     ticks    ns      us
0       0        0       0
1       6270     15675   15
2       5506     13765   13
3       5496     13740   13
4       5490     13725   13
5       5488     13720   13
6       5498     13745   13
```
</details>

<details open>
<summary>Correct, unoptimized</summary>

```
idx     ticks    ns      us
0       0        0       0
1       20847    52117   52
2       19993    49982   49
3       19835    49587   49
4       19829    49572   49
5       19819    49547   49
6       19837    49592   49
```
</details>

<details open>
<summary>Correct, H refactor (partial)</summary>

```
idx     ticks    ns      us
0       0        0       0
1       15873    39682   39
2       14935    37337   37
3       14975    37437   37
4       14813    37032   37
5       14803    37007   37
6       14959    37397   37
```
</details>

<details open>
<summary>Correct, H refactor + S⁻¹ swap</summary>

```
idx     ticks    ns      us
0       0        0       0
1       17783    44457   44
2       16665    41662   41
3       16533    41332   41
4       16629    41572   41
5       16515    41287   41
6       16507    41267   41
```
</details>

<details open>
<summary>Correct, H refactor (final form, S⁻¹ kept)</summary>

```
idx     ticks    ns      us
0       0        0       0
1       11914    29785   29
2       11028    27570   27
3       10975    27437   27
4       10997    27492   27
5       10955    27387   27
6       10973    27432   27
```
</details>

<details open>
<summary>Full EKF @ 480 MHz (single successful boot)</summary>

```
idx     ticks    ns      us
0       0        0       0
1       13399    27914   27
2       11839    24664   24
3       11929    24852   24
4       11735    24447   24
5       11721    24418   24
6       11921    24835   24
```

Note: after a board reset, the firmware would not boot at this clock — the STM32H755ZI does not support 480 MHz out of the box and requires SMPS/VOS power-configuration changes to do so reliably.
</details>

<details open>
<summary>Fast tanh/exp approximations (final)</summary>

```
idx     ticks    ns      us
0       0        0       0
1       11019    22956   22
2       9873     20568   20
3       9827     20472   20
4       9845     20510   20
5       9839     20497   20
6       9847     20514   20
```
</details>
