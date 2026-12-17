# futoshiki-blitz-1217

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/jehan771/futoshiki-blitz-1217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/jehan771/futoshiki-blitz-1217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki batch solver in pure Python (`main.py`, standard library only).
Reads the batch from the single file in `/input/` (`<id>.in`) and writes the
solved grids to `/output/<id>.out`; run by hand with no `/input`, it reads
stdin and writes stdout instead.

## Algorithm

- Each cell's candidates are a bitmask domain. A FIFO work queue propagates:
  a singleton value is removed from its row/column peers, and each
  inequality `a < b` trims `a` below `max(b)` and `b` above `min(a)`
  (byte-table lookups for the keep-masks), so bounds travel through chains
  of empty cells.
- Hidden singles are checked only in rows/columns whose cells changed
  since the last scan (dirty-unit bitmask), using the once/twice bit trick
  to find values present in exactly one cell of a unit.
- Search branches on a minimum-domain cell (found via a C-speed
  `bytes.translate` popcount scan; ties among 2-cells go to the most
  inequality neighbours) and tries values least-constraining first
  (peer occurrences, double weight for 2-cell peers, plus inequality
  neighbours).
- Geometry (peers/units) is built lazily per grid size and cached across
  the batch; parsing is a single `map(int, data.split())`.

## Run it

```sh
python3 -P -s main.py < sample.txt
```
