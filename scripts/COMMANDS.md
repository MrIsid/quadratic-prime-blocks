# Exact commands of the campaigns

## Planning a campaign with the joint key (qgen v8.1)

```sh
# 1. estimate costs on the machine that will run the campaign (about a minute at L = 41)
qgen plan --L 41 --X 4000000000 --rkey 1.5 --budget 1000      # budget in thread-hours of this machine
# 2. run the chosen row: same --rkey and key threshold in every portion, |D| <= dhi split into portions
qgen top --L 41 --X 4000000000 --rkey 1.5 --score <key threshold> --dlo <lo> --dhi <hi>
```

The rows of `plan` give, for each budget, the bound `--dhi`, the key threshold, the number of
selected discriminants, the share of the budget spent on scanning, and the model share of all
blocks. Small |D| are searched almost exhaustively, so the cost per unit of |D| is highest near
zero: split the range into portions of roughly equal cost, e.g. by decades of |D|.

## Historical campaigns (qgen v7, no key)

These are the `qgen` (version 7) invocations behind the campaigns in Table 5 of the paper.
`--score` fixes the window-score threshold, so that all portions of one campaign process the same
set of discriminants; `--dlo/--dhi` split the range of |D| into portions (here E12 = 10^12).

## Length >= 38

```sh
# exhaustive, all blocks with values <= 1e7 (Theorem 7.3)
qgen all --L 38 --X 10000000 --T 77
# targeted run that found the block of length 39 (first portion), top 1% of discriminants
qgen top --L 38 --X 40000000 --score 3.200822 --dlo 0 --dhi 2000000000000
```

## Length >= 41, 90-thread server

```sh
# X = 3e8, top 1%, |D| <= 1e13 in portions of 2e12 (a..e); 0.2% random control sample
qgen top --L 41 --X 300000000 --score 3.221883 --control 0.2 --dlo $((i*E12)) --dhi $(((i+2)*E12))   # i = 0,2,...,8
# X = 1e9, top 1%, |D| <= 2e12 (f, g)
qgen top --L 41 --X 1000000000 --score 3.059513 --control 0.2 --dlo $((i*E12)) --dhi $(((i+1)*E12))  # i = 0,1
```

## Length >= 41, 180-thread server

```sh
# t1: X = 3e8, top 1%, 1e13 < |D| <= 3e13
qgen top --L 41 --X 300000000 --score 3.221883 --dlo $((i*E12)) --dhi $(((i+2)*E12))   # i = 10,12,...,28
# t2: X = 3e8, band between top 3% and top 1%, |D| <= 1e13
qgen top --L 41 --X 300000000 --score 1.242823 --score-max 3.221883 --dlo $((i*E12)) --dhi $(((i+2)*E12))   # i = 0,2,...,8
# t3: X = 3e8, top 1%, 3e13 < |D| <= 5e13
qgen top --L 41 --X 300000000 --score 3.221883 --dlo $((i*E12)) --dhi $(((i+2)*E12))   # i = 30,32,...,48
# X = 6e8, top 1%, |D| <= 4e13 (started, then paused)
qgen top --L 41 --X 600000000 --score 3.147771 --dlo $((i*E12)) --dhi $(((i+2)*E12))   # i = 0,2,...,38
```

## Recheck for the paper (positive discriminants, 10^7)

```sh
qgen search --L 38 --X 10000000 --T 77 --sign pos --dlo 0 --dhi 300000000000
qgen search --L 38 --X 10000000 --T 77 --sign pos --dlo 300000000000 --dhi 600000000000
qgen search --L 38 --X 10000000 --T 77 --sign pos --dlo 600000000000 --dhi 900000000000
qgen search --L 38 --X 10000000 --T 77 --sign pos --dlo 900000000000 --dhi 2000000000000
qgen anchor --L 38 --X 10000000 --T 77
```
