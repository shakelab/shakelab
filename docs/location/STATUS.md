# Location development checkpoint

[ShakeLab documentation](../README.md) › [Status](../STATUS.md) › Location

Updated: 2026-11-30.

At the inspected baseline, remote branch a-develop contains one
exclusive commit,
[f5e6e037](https://github.com/shakelab/shakelab/commit/f5e6e0377c36ec0831b65784a2d5d66bc1055838),
adding earthquake location and travel-time tools, reference layered
models, examples and tests under the location namespace. It is not
part of the inspected develop baseline and is 75 commits behind it.

The branch includes homogeneous and layered location, relative
location, travel-time solvers and reference model loading. See its
[examples](https://github.com/shakelab/shakelab/tree/a-develop/examples/location).

No code or tests on that branch were executed during this checkpoint.
Do not infer compatibility with current time, signal I/O or geodetic
APIs. Next: review the exclusive commit and the desired package
boundary, then port or integrate on a purpose-named branch from the
current develop baseline. Run location tests, scientific reference
comparisons and relevant full regressions. Preserve the existing
branch until the integration is reviewed.
