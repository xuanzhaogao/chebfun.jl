# ode78 and ode89

Implementation is blocked on the approved coefficient source. Verner's
[SFU index](https://www.sfu.ca/~jverner/) returned HTTP 404. Both requested
table URLs also returned HTTP 404:

- [`RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb`](https://www.sfu.ca/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb)
- [`RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb`](https://www.sfu.ca/~jverner/RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb)

The same file paths on `www.math.sfu.ca` redirected to the SFU Mathematics
homepage and returned HTML. The index was needed to locate the matching
continuous-extension tables. No coefficient data was obtained.

The task's stop condition applied before implementation. The solver and
wrapper port, coefficient verification, MATLAB comparisons, and Julia test
runs remain pending.
