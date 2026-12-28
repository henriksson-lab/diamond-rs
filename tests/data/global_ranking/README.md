
## Round 24 regeneration (ES-1)

2 files here were regenerated from the port after it stopped emulating the
GCC FMA contraction of the ALP area and corrected bit score (AUDIT_DECISIONS.md,
round 24 ES-1). They differ from the oracle output only in the last 1-3 ULP of
the f64 corrected bit score (byte offset 24 of each 32-byte edge record); every
other byte, including record order and count, is unchanged. Hashes in the
source manifests refer to the oracle files.
