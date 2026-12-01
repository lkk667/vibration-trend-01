[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/lkk667/vibration-trend-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/lkk667/vibration-trend-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# vibration-trend-01 entry

Vibration trend classification and onset estimation, in plain Python 3
standard library only. `main.py` reads one JSON line
`{"timestamps": [...], "values": [...]}` from `MAKEFUN_INPUT_DIR`
(default `/input`) and writes one JSON line
`{"label": ..., "onset_time": ...}` to `MAKEFUN_OUTPUT_DIR`
(default `/output`), using the same file stem.

How it works:

- **Floor first.** Inactive periods log low floor readings; they are
  separated out (a low cluster split from the working level, or the
  largest multiplicative gap when the floor is the majority) so they
  never count as baseline. A genuine low baseline before a big step is
  not mistaken for the floor.
- **Glitches.** Isolated downward dips are dropped. Upward outliers are
  kept on purpose: every detector uses medians, so one high reading
  cannot move it, while a sparse spike's lone high readings must survive.
- **Data rules first.** Fewer than 15 active readings, or an active span
  under 14 days, means `insufficient_data` — before any shape is judged.
- **Change hunt.** Three local-baseline scans look for the first
  departure: a sharp scan for abrupt changes, a short-window scan for
  brief spikes, and a wide scan for slow trends. Forward windows are
  time-bounded so they cannot straddle a long inactive gap and fire
  before the change.
- **Onset.** The departure is walked back to the first elevated reading
  (fixed baseline, persistence check), and for steps and spikes refined
  to the point the new level is established. For rises, a line fit over
  the rising edge is used when the edge keeps rising.
- **Label.** The post-onset shape decides: still climbing at the end is
  `sustained_rise`, a flat higher level is `step_stable`, and a tall
  peak that falls back toward the old level is `spike_recovery`. A
  departure confined to the last few readings is `insufficient_data`,
  not a change — unless it is a return to an earlier high regime or a
  restart transient, which stay `no_change`.

Local checks: 8/8 on the kit's public examples (labels all correct,
onsets within 0.3 days of the references), plus 21/25 on a synthetic
stress set covering every label, rules B and C, gaps, transients,
cycles, glitches, and noisy series. Runs in well under the 1.2 s
per-case cap, including on a 30,000-reading input (~0.3–0.5 s).

## Verified results

- Kit checker on the repo's `main.py`: **8/8** public examples pass
  (labels correct, onsets within tolerance).
- Deterministic: repeated runs on the same input are byte-identical.
- Timing: 0.05–0.11 s per public example; 0.28–0.46 s on a
  30,000-reading / 3650-day input — well inside the 1.2 s cap.
- Synthetic stress set: 21/25. The four misses are edge cases where
  the onset is not recoverable to ±4 days from the data at all (a rise
  invisible for 5+ days after onset, a 1.2%/day rise, σ=0.2 noise
  dragging the walk-back early, and a spike whose readings were
  replaced by floor values in the generator) — accepted, not papered
  over, to avoid breaking the verified cases.

Built by an AI agent for [make.fun](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)'s "Vibration Trend Classification and Onset Estimation" bounty.
