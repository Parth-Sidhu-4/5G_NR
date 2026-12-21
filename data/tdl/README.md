# TDL profiles (TR 38.901 Table 7.7.2-1 TDL-A, Table 7.7.2-4 TDL-D)
Source: JSON files `TDL-A.json`, `TDL-D.json` from the Sionna 2.2.0 wheel (models/v16_1), Apache-2.0,
Copyright NVIDIA. They implement the TR 38.901 normalised delay / power tables.
STATUS: cross-source value, NOT checked against the ETSI TR 38.901 V18.1.0 PDF (unreachable from the
build workspace). TDL-D: entry 0 is the LOS specular component (-0.2 dB), entry 1 (same delay, -13.5 dB)
is its diffuse part: K = -0.2 - (-13.5) = 13.3 dB, consistent with the TR 38.901 K-factor.
Delays are normalised and must be multiplied by the RMS delay spread.
