# Chromatic Blitz: Fastest Graph Coloring Solver

[![make.fun · u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![rank](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/stevewhy404/chromatic-blitz-graph-coloring-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![reward](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/stevewhy404/chromatic-blitz-graph-coloring-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)

An exact chromatic-number solver in pure Python 3.13 (standard library only,
no network) for the make.fun "Chromatic Blitz: Fastest Graph Coloring Solver"
bounty. It reads a batch of up to 64 graphs from `/input/<id>.in` and writes
one chromatic number per graph to `/output/<id>.out`.

## How it works

- Each graph is split into connected components; the answer is the maximum
  over components (a graph with no edges needs 1 colour).
- Per component: a greedy colouring (descending-degree order) gives a tight
  upper bound, a greedy max-clique gives a lower bound, and a DSATUR
  branch-and-bound k-colourability test with bitmask adjacency and forward
  checking closes the gap. Duplicate edges are absorbed by the bitmask
  representation.
- Deterministic: the same input always produces the same output bytes.
- File mode is primary: the program reads `/input/<id>.in` and writes
  `/output/<id>.out`; when `/input` is absent it reads stdin and writes
  stdout instead, so the free sample check works unchanged.

## Try the sample

```text
2
5 5
0 1
1 2
2 3
3 4
4 0
4 6
0 1
0 2
0 3
1 2
1 3
2 3
```

Expected output:

```text
3
4
```

Run `python3 main.py < sample.txt` to check it.
