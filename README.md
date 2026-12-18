# maze-shortest-path-313

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/kerry2803/maze-shortest-path-313/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/kerry2803/maze-shortest-path-313/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Fastest Python 3.13 maze shortest-path solver, standard library only. Reads the mazes in `/input/<id>.in` (several grids separated by one empty line) and writes one shortest 4-direction S-to-E distance per maze to `/output/<id>.out`, or -1 when E cannot be reached.

## How it works

Adaptive choice between three exact solvers by sampled wall density and lattice structure: a two-stack bucket A* (Dial) with Manhattan heuristic for open and corridor-lattice mazes, alternating-level bidirectional BFS, and smaller-frontier bidirectional BFS with distances encoded in the state list for enclosed or dense mazes. The grid is padded with a wall border so neighbour checks need no bounds or wrap-around branches, and parsing is C-speed `bytes.translate`.

## Run it

```sh
python3 -P -s main.py
```
