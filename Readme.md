# Efficient and Cost-Effective Influence and Blocker Minimization

Code for the **Blocker Minimization (BM)** experiments.

The code for the **Influence Minimization (IMIN)** problem is available at
<https://github.com/wjh0116/IMIN>.

## Build

```bash
make          # compiles BM (C++17 + POSIX, bundled SFMT RNG)
make clean
```

## Run

```bash
./BM -dataset <folder> -rumorNum <|S|> -algo <Base|Heur|APP|APP+> \
     -delta <δ> -eta_ratio <ratio> [-gamma <γ>]
```

| Flag         | Meaning                                          | Example            |
|--------------|--------------------------------------------------|--------------------|
| `-dataset`   | Dataset folder                                   | `dataset/Facebook` |
| `-rumorNum`  | Seed set size `|S|`; picks `rumorSet_<num>.txt`  | `10`               |
| `-algo`      | `Base` / `Heur` / `APP` / `APP+`                 | `APP+`             |
| `-delta`     | Failure probability `δ`                          | `0.01`             |
| `-eta_ratio` | Threshold ratio; `η = eta_ratio × Ê[I(S)]`      | `0.2`              |
| `-gamma`     | Sampling `γ` (needed by `Heur`; default `0.1`)   | `0.1`              |

Example:

```bash
./BM -dataset dataset/Facebook -rumorNum 10 -algo APP+ -delta 0.01 -eta_ratio 0.2
```

The four algorithms: **Base** (Pham et al. baseline), **Heur** (Heur-BM),
**APP** (App-BM), **APP+** (App-BM+).

## Dataset format

Each dataset folder (e.g. `dataset/EmailCore`, `dataset/Facebook`) contains:

| File               | Description                                                       |
|--------------------|-------------------------------------------------------------------|
| `attribute.txt`    | `n=<#nodes>` and `m=<#edges>`                                      |
| `graph.txt`        | Text edge list, one per line: `u v p`                             |
| `graph_ic.inf`     | Binary edge list read by `BM` (`m` × `int u, int v, double p`)     |
| `rumorSet_<k>.txt` | Seed set `S`, one node id per line                                 |



## Output

Appended to `results/res_<dataset>_|S|=<num>_ETAratio=<ratio>_algo=<algo>`,
one tab-separated line per run:

```
<|B|>    <ratio>    <time>
```

`|B|` = blocker set size, `ratio` = `D(B)/η` (≥ 1.0 means threshold met),
`time` = seconds.


