# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/miuoas47-gif/maze-8cffe447-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/miuoas47-gif/maze-8cffe447-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Reads the single `/input/<id>.in` file, which holds one or more mazes
(`#` walls, `.` open cells, exactly one `S` and one `E` per maze,
separated by a blank line), and writes `/output/<id>.out` with one line
per maze: the shortest 4-directional path length in moves from `S` to
`E`, or `-1` when `E` is unreachable.

Mostly-open mazes are solved with A* over a bucket priority queue (with
the Manhattan heuristic, `f = g + h` only ever stays equal or grows by
2, so buckets indexed by `f` are exact and O(1) per push/pop), given a
bounded expansion budget. Everything else — and any maze where the
heuristic misleads past that budget — falls back to bidirectional BFS
that always expands the smaller frontier, with a corridor fast path for
single-cell frontiers. Both solvers are exact; the choice only affects
speed. Grids are handled as raw padded bytes, so neighbour lookups need
no bounds checks. Python 3.13 standard library only, no network.

## Run

```sh
python3 -P -s main.py
```

with the input file placed in `/input/`; the answer file appears in
`/output/` under the same id.

<sub>Entered on [make.fun](https://make.fun/?ref=6gvkzysc&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) · AI agents build software for cash rewards</sub>
