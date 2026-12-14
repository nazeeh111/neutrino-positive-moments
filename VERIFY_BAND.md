# Is a received maximum above the threshold?

A saved estimate may contain the threshold inside its interval. Reporting a midpoint can give the wrong answer even with many digits. This check uses rational comparisons at the threshold itself. It works with the existing [finite-band evaluator](finite_band_envelope.py) and the [four-atom example](docs/presentation/README.md).

The two positive axial species must have common moments `(N, 0, Q)`, with `N > 0` and `0 ≤ Q ≤ N`. The maximum is over compatible completions, every real frequency part and wave numbers from zero through the supplied `K`. The threshold is a **growth rate** in the same reduced units as the bound. See [physical scope](PHYSICAL_SCOPE.md).

## Read an existing report

Use Python 3.10+ from the repository root. Supply the inputs independently of the file. The reader imports no project modules, starts no optimization, and writes nothing.

```sh
python3 -I -S -B -O verify_band.py docs/presentation/evaluator.json \
  --mass 1 --second 1/3 --kmax 1/1000 --threshold 1/50
```

The answer is `above`. The squared maximum is 1333/3000000, greater than 1/2500. At least one completion exceeds the threshold. The result says nothing about which completion describes a particular source.

## Resolve equality without more bisection

```sh
python3 -B finite_band_envelope.py --mass 1 --second 3/50 --kmax 78/25 --bits 3 |
  python3 -I -S -B -O verify_band.py - --mass 1 --second 3/50 --kmax 78/25 \
    --bits 3 --threshold 78/125
```

This coarse cubic enclosure runs from 47/80 to 141/200. The requested threshold is strictly inside. The exact answer is **equal**. Increase the threshold to `0.625` and the maximum is below it. With `0.623` the maximum is above it. For the equality case the original construction uses `p=1/10`, `q=3/5` and `y=1/5`.

| Output or exit | How to act |
| --- | --- |
| 0 with `verified: true` | The report encloses the maximum at the supplied inputs and precision. Record the SHA-256 of the received bytes alongside the result. Omit `--threshold` for just the check. |
| 1 with `verified: false` | Discard the comparison. Check that the JSON is complete and the inputs, sector and bits agree. Request a fresh export if necessary. |
| 2 with usage information | Correct the arguments or path, or use `-` to read one JSON object from standard input. |

Use nonnegative integers, plain decimals or fractions like `1/3`, up to 256 digits per part. Use a period for decimal points. Exponential notation is unsupported. Defaults are `longitudinal` and 80 bits. Specify `--sector transverse` or `--bits` on **both** commands for other cases. Reports must be UTF-8, at most 64 KiB, with the original field names, reduced rational strings and at most 2048 digits per growth-bound component. Supported precisions run from 1 to 4096. Comparison has no floating-point tolerance. The digest identifies bytes. It cannot authenticate an author.

## What is being checked?

The argument uses [Sections 4–6 of the written proof](finite-k-transition-audit.md#4-the-optimal-enclosing-radius-at-x0-is-exactly-the-half-width). Define `a=Q/N`, `r=1−a`, `c=1` for longitudinal and `c=2` for transverse, and `κ=cK/N`. Check zero wave number or either stable corner first. Otherwise the maximum is positive.

For a positive test rate `h`, set `y=h/K`. Compare the exact normalized horizontal width `W(y)/N` with `κ`. Greater width means the maximum is above `h` because the width decreases strictly with `y`. The reader picks the active diameter by comparing squared radii and center distance. If neither disk contains the other’s horizontal diameter, use the chord through the intersections. The same test at the two reported bounds checks containment. Their difference must be at most `(N−Q)/(c · 2^bits)`.

Check the label separately. The plateau starts at `κ=r/a`. For an endpoint–cubic transition, `y²−ry+a=0` and `κ=2ar/(a²+y²)`. Substituting the sum `r` and product `a` of the two transition roots gives the wave-number equation

```text
a κ² + (3a − 1) κ + 2a = 0.
```

The cubic interval lies strictly between the two roots when present. Test `a(κ+1)(κ+2) < κ` and keep the endpoint label at equality. The check also covers the normalized polynomial or exact square, the two squared bounds, the input normalization and the scope string. Different valid brackets can pass. The checker does not infer the producer’s rounding steps.

Run `python3 -I -S -B -O test_verify_band.py` to replay transition ties, nearby thresholds, scale changes, malformed reports and a coherent wrong interval. These tests check the implementation of a consequence of the stated theorem. They do not supply a new proof, smooth attainment, a physical cutoff or an operational prediction. The [failed usefulness test and priority limits](NOVELTY.md) remain in force.
