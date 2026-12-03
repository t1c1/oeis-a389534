# Shortest loop touching every cell of an n × n grid: n = 11 to 14

OEIS [A389534](https://oeis.org/A389534) is the Chebyshev length of the shortest closed loop that touches every cell of an n × n grid. The entry lists terms through n = 10. This repository settles the next four.

| n | a(n) | Lower bound | Loop |
|---:|---:|---|---|
| 11 | **49** | exact certificate: 95 weighted cuts, bound 97/2 | `loop_11.json` |
| 12 | **56** | exact certificate: 95 weighted cuts, bound 56 | `loop_12.json` |
| 13 | **67** | integer programme solved to optimality (HiGHS), log in `solve_13.log` | `loop_13.json` |
| 14 | **76** | exact certificate: 89 weighted cuts, bound 76 | `loop_14.json` |

![The four loops](loops.svg)

All four values match the lengths found independently by the sequence's author ([tomka700/Minimal-loop](https://github.com/tomka700/Minimal-loop)).

## Check it

```sh
python3 verify.py cert_11.json loop_11.json
python3 verify.py cert_12.json loop_12.json
python3 verify.py cert_14.json loop_14.json
```

`verify.py` uses integer and rational arithmetic only, needs no packages, and shares no code with the solver. Each run checks the certificate, checks the loop, and prints the term.

## The model

Loops move between grid vertices, as in the entry's own computation. Two reductions make the search finite:

- A straight move between two vertices can be replaced by king moves of the same total Chebyshev length that touch at least the same cells.
- Moving any vertex on the outer boundary to the nearest inner vertex never lengthens the loop and never loses a cell.

So a loop is a closed walk of king moves on the points (1..n-1)², and a point touches the four cells around it.

## The lower bound

The corner cell (0,0) is touched only by the point (1,1), so every loop visits (1,1). Let S be any set of points that leaves out (1,1) and contains every point touching some cell. The loop must enter S and leave it, so it crosses the boundary of S at least twice.

A certificate assigns positive weights to such sets so that every king move is charged at most 1 in total. Summing over the moves of a loop, its length is at least twice the total weight. For n = 11 the total weight is 97/4, so every loop has length at least 48.5, and a whole number of moves makes that 49.

## The loops

Each `loop_N.json` holds the loop as an ordered tour of points and as a list of moves with multiplicities. The loops for n = 11 to 14 use 33, 46, 53 and 64 diagonal moves, more than the fully efficient loops of the same length, so shortest loops are not unique in their mix of moves.

## How the certificates were found

`solve.py` adds cuts to a linear programme by max-flow separation, then solves one integer programme that also forces connectivity through a flow system. `cert.py` solves the dual of the linear programme and converts the weights to exact fractions. Both need numpy and scipy.

`solve.py` returns the eight nontrivial terms already in the entry: 4, 8, 12, 16, 22, 28, 35, 42 for n = 3 to 10.
