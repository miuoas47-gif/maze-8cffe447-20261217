#!/usr/bin/env python3
"""Fastest maze shortest-path solver (Python 3.13, standard library only).

Reads the single file in /input, solves every maze in it, and writes one
answer per maze to the matching file in /output: the length in moves of
the shortest 4-directional S->E path that never crosses a wall, or -1
when E is unreachable.

Algorithm
---------
Each maze is kept as raw bytes, padded above and below with a row of
walls.  With stride = columns + 1 (the newline of each row is itself a
blocked cell), the four neighbours of a cell are always idx-1, idx+1,
idx-stride and idx+stride, with no bounds checks and no row wrap-around.

Two exact solvers share that layout, chosen by wall density:

* Mostly-open mazes go to A* with the Manhattan heuristic.  Because one
  step changes g by +1 and h by +-1, f = g + h only ever stays equal or
  grows by 2, so a list of buckets indexed by (f - h_start) / 2 is an
  exact priority queue with O(1) pushes and pops.  A* is given an
  expansion budget: on mazes where the heuristic misleads (a long wall
  detour, an unreachable target in a huge open area) it gives up early
  instead of exploring the whole grid with heuristic overhead.

* Everything else -- and every maze A* abandons -- goes to bidirectional
  BFS, always expanding the smaller frontier one level at a time, which
  keeps unreachable targets with a small component cheap.  When a
  frontier is a single cell, a corridor fast path walks it step by step
  (in chunks, so the other side still gets turns) instead of allocating
  a fresh frontier list per level; this is what makes long winding
  corridors and perfect mazes fast.

Both solvers return the exact shortest distance; the choice between
them only affects speed, never the answer.
"""

import os
from array import array

# Translation tables mapping a grid byte to a mark byte.
# A*: 3 = wall/newline, 0 = open (closed cells are marked 1 in place).
ASTAR_TABLE = bytes(3 if i in (35, 10) else 0 for i in range(256))
# Bidirectional BFS: 3 = wall/newline, 1 = reached from S, 2 = reached
# from E, 0 = open and unreached.
BFS_TABLE = bytes(
    3 if i in (35, 10) else 1 if i == 83 else 2 if i == 69 else 0
    for i in range(256)
)

# A* is only attempted when at least this fraction of cells is open:
# below it (perfect mazes, snake corridors) bidirectional BFS wins.
# Expressed as a ratio to keep the test in integers.
OPEN_NUM = 2
OPEN_DEN = 3

# A* expansion budget bounds; the budget itself scales with the number
# of open cells, so abandoning A* costs only a bounded fraction of the
# fallback search.
BUDGET_MIN = 3000
BUDGET_MAX = 34000

# Corridor walks run at most this many steps before the other BFS side
# gets a turn again.
CORRIDOR_CHUNK = 64


def astar(padded, stride, start, goal, budget):
    """Bucket-queue A*.  Returns the distance, -1 if unreachable, or
    None if the expansion budget ran out (caller falls back to BFS)."""
    mark = bytearray(padded.translate(ASTAR_TABLE))
    goal_row, goal_col = divmod(goal, stride)
    # g-scores; array multiplication fills this in C without a Python
    # loop over what may be 400k cells.
    gscore = array("i", [1000000000]) * len(padded)
    gscore[start] = 0
    # buckets[i] holds (cell, g) entries whose f equals h_start + 2*i.
    buckets = [[(start, 0)]]
    index = 0
    expansions = 0
    while True:
        bucket = buckets[index]
        if index + 1 == len(buckets):
            buckets.append([])
        next_bucket = buckets[index + 1]
        push_here = bucket.append
        push_next = next_bucket.append
        while bucket:
            cell, g = bucket.pop()
            if mark[cell]:
                continue  # wall (never pushed) or already closed
            mark[cell] = 1
            if cell == goal:
                return g
            expansions += 1
            if expansions > budget:
                return None
            row, col = divmod(cell, stride)
            ng = g + 1
            # A step that reduces the Manhattan distance keeps f in
            # this bucket; any other step moves it to the next bucket.
            neighbour = cell - 1
            if not mark[neighbour] and ng < gscore[neighbour]:
                gscore[neighbour] = ng
                if col > goal_col:
                    push_here((neighbour, ng))
                else:
                    push_next((neighbour, ng))
            neighbour = cell + 1
            if not mark[neighbour] and ng < gscore[neighbour]:
                gscore[neighbour] = ng
                if col < goal_col:
                    push_here((neighbour, ng))
                else:
                    push_next((neighbour, ng))
            neighbour = cell - stride
            if not mark[neighbour] and ng < gscore[neighbour]:
                gscore[neighbour] = ng
                if row > goal_row:
                    push_here((neighbour, ng))
                else:
                    push_next((neighbour, ng))
            neighbour = cell + stride
            if not mark[neighbour] and ng < gscore[neighbour]:
                gscore[neighbour] = ng
                if row < goal_row:
                    push_here((neighbour, ng))
                else:
                    push_next((neighbour, ng))
        if not next_bucket:
            return -1
        index += 1


def bidirectional_bfs(padded, stride, start, goal):
    """Bidirectional BFS expanding the smaller frontier, with a
    corridor fast path for single-cell frontiers.  Returns the exact
    shortest distance or -1."""
    mark = bytearray(padded.translate(BFS_TABLE))
    frontier_a = [start]
    frontier_b = [goal]
    dist_a = 0
    dist_b = 0
    code_a = 1
    code_b = 2
    while frontier_a and frontier_b:
        if len(frontier_a) > len(frontier_b):
            frontier_a, frontier_b = frontier_b, frontier_a
            dist_a, dist_b = dist_b, dist_a
            code_a, code_b = code_b, code_a
        if len(frontier_a) == 1:
            # Corridor fast path: walk the single frontier cell while
            # it has exactly one unreached neighbour.  Stepping onto a
            # cell reached by the other side closes a shortest path of
            # dist_a + 1 + dist_b (the first such contact is optimal:
            # any shorter path would have made the frontiers meet in
            # an earlier level).
            cell = frontier_a[0]
            steps = 0
            branched = False
            while steps < CORRIDOR_CHUNK:
                count = 0
                nxt = nxt2 = nxt3 = nxt4 = -1
                neighbour = cell - 1
                m = mark[neighbour]
                if m == 0:
                    nxt = neighbour
                    count = 1
                elif m == code_b:
                    return dist_a + dist_b + 1
                neighbour = cell + 1
                m = mark[neighbour]
                if m == 0:
                    if count == 0:
                        nxt = neighbour
                    elif count == 1:
                        nxt2 = neighbour
                    elif count == 2:
                        nxt3 = neighbour
                    else:
                        nxt4 = neighbour
                    count += 1
                elif m == code_b:
                    return dist_a + dist_b + 1
                neighbour = cell - stride
                m = mark[neighbour]
                if m == 0:
                    if count == 0:
                        nxt = neighbour
                    elif count == 1:
                        nxt2 = neighbour
                    elif count == 2:
                        nxt3 = neighbour
                    else:
                        nxt4 = neighbour
                    count += 1
                elif m == code_b:
                    return dist_a + dist_b + 1
                neighbour = cell + stride
                m = mark[neighbour]
                if m == 0:
                    if count == 0:
                        nxt = neighbour
                    elif count == 1:
                        nxt2 = neighbour
                    elif count == 2:
                        nxt3 = neighbour
                    else:
                        nxt4 = neighbour
                    count += 1
                elif m == code_b:
                    return dist_a + dist_b + 1
                if count == 0:
                    # The only frontier cell is a dead end, so this
                    # side's whole component is explored without
                    # reaching the other side.
                    return -1
                if count > 1:
                    mark[nxt] = code_a
                    mark[nxt2] = code_a
                    frontier_a = [nxt, nxt2]
                    if count > 2:
                        mark[nxt3] = code_a
                        frontier_a.append(nxt3)
                    if count > 3:
                        mark[nxt4] = code_a
                        frontier_a.append(nxt4)
                    dist_a += 1
                    branched = True
                    break
                mark[nxt] = code_a
                dist_a += 1
                cell = nxt
                steps += 1
            if not branched:
                frontier_a = [cell]
                if len(frontier_b) <= 2:
                    # Both sides are in corridors; alternate chunks so
                    # neither side races far past the meeting point.
                    frontier_a, frontier_b = frontier_b, frontier_a
                    dist_a, dist_b = dist_b, dist_a
                    code_a, code_b = code_b, code_a
            continue
        new_frontier = []
        append = new_frontier.append
        for cell in frontier_a:
            neighbour = cell - 1
            m = mark[neighbour]
            if m == 0:
                mark[neighbour] = code_a
                append(neighbour)
            elif m == code_b:
                return dist_a + dist_b + 1
            neighbour = cell + 1
            m = mark[neighbour]
            if m == 0:
                mark[neighbour] = code_a
                append(neighbour)
            elif m == code_b:
                return dist_a + dist_b + 1
            neighbour = cell - stride
            m = mark[neighbour]
            if m == 0:
                mark[neighbour] = code_a
                append(neighbour)
            elif m == code_b:
                return dist_a + dist_b + 1
            neighbour = cell + stride
            m = mark[neighbour]
            if m == 0:
                mark[neighbour] = code_a
                append(neighbour)
            elif m == code_b:
                return dist_a + dist_b + 1
        dist_a += 1
        frontier_a = new_frontier
    return -1


def solve(block):
    """Solve one maze given as its raw bytes (rows joined by '\\n',
    with or without a trailing newline)."""
    newline = block.find(10)
    cols = newline if newline != -1 else len(block)
    stride = cols + 1
    padding = b"#" * stride
    padded = padding + block + padding
    start = padded.find(83)  # 'S'
    goal = padded.find(69)  # 'E'
    start_row, start_col = divmod(start, stride)
    goal_row, goal_col = divmod(goal, stride)
    if abs(start_row - goal_row) + abs(start_col - goal_col) == 1:
        return 1
    rows = (len(block) + 1) // stride
    open_cells = block.count(46) + 2  # '.' plus S and E
    if open_cells * OPEN_DEN >= rows * cols * OPEN_NUM:
        budget = open_cells // 8
        if budget < BUDGET_MIN:
            budget = BUDGET_MIN
        elif budget > BUDGET_MAX:
            budget = BUDGET_MAX
        answer = astar(padded, stride, start, goal, budget)
        if answer is not None:
            return answer
    return bidirectional_bfs(padded, stride, start, goal)


def main():
    names = sorted(os.listdir("/input"))
    inputs = [name for name in names if name.endswith(".in")] or names
    name = inputs[0]
    with open(os.path.join("/input", name), "rb") as handle:
        data = handle.read()
    blocks = data.split(b"\n\n")
    if blocks and not blocks[-1]:
        blocks.pop()
    answers = [str(solve(block)) for block in blocks]
    os.makedirs("/output", exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join("/output", stem + ".out"), "w") as handle:
        handle.write("\n".join(answers))
        handle.write("\n")


if __name__ == "__main__":
    main()
