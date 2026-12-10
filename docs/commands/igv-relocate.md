# igv-relocate

Rewrites path prefixes in existing IGV session files, in place. Use it after
moving results to another server or mount point.

```bash
vcf2curator igv-relocate results/P-0001/igv/*.xml \
    --replace /old/server/results=/new/server/results
```

## Behaviour

- Rewrites `Resource/@path` and `Track/@id` in each session.
- `--replace OLD=NEW` is repeatable. A prefix matches a whole path or a
  leading directory, so `/data/run1` does not match `/data/run10`.
- When several prefixes match, the first one given wins.
- With `--dry-run`, it reports how many paths would change and writes nothing.

!!! tip
    Sessions written with `igv-session --path-style relative` survive a move of
    the whole results tree without being rewritten.

## Options

| Option | Required | Description |
|---|---|---|
| `SESSION.xml ...` | yes | IGV session files to rewrite (arguments). |
| `--replace OLD=NEW` | yes | Path prefix mapping (repeatable). |
| `--dry-run` | | Report changes without writing files. |
