# Formalization provenance (v12)

This file records the exact external Lean sources cited by the manuscript. The source identity is immutable: repository `the-omega-institute/trureturing`, revision `434cd5ce5a33609c7d2ecd2d450931460a8d1858`. Each source was retrieved as raw content with `gh api` and read before this package was prepared. No Lean or Lake process was run in this revision.

Canonical data repository URL: https://github.com/the-omega-institute/residue-sums-pq-data

## Retrieval

The verification commands were:

```sh
gh api 'repos/the-omega-institute/trureturing/contents/D5/S0/Certificates/MercaResidueSumEvenOrderRefutation.lean?ref=434cd5ce5a33609c7d2ecd2d450931460a8d1858' -H 'Accept: application/vnd.github.raw'
gh api 'repos/the-omega-institute/trureturing/contents/D5/S3/Arith/Congruence/MercaLiftedResidueSumPrimeOrder.lean?ref=434cd5ce5a33609c7d2ecd2d450931460a8d1858' -H 'Accept: application/vnd.github.raw'
```

## `D5/S0/Certificates/MercaResidueSumEvenOrderRefutation.lean`

- Immutable source URL: https://github.com/the-omega-institute/trureturing/blob/434cd5ce5a33609c7d2ecd2d450931460a8d1858/D5/S0/Certificates/MercaResidueSumEvenOrderRefutation.lean
- GitHub API URL: https://api.github.com/repos/the-omega-institute/trureturing/contents/D5/S0/Certificates/MercaResidueSumEvenOrderRefutation.lean?ref=434cd5ce5a33609c7d2ecd2d450931460a8d1858
- SHA-256 of raw source read via `gh api`: `e04b1bcca6b88a623dbef878bd4c6e7927b6115be8ea7934fef058a16db070c4`
- Namespace: `D5.S0.Certificates.MercaResidueSumEvenOrderRefutation`
- Exact declarations: `D5.S0.Certificates.MercaResidueSumEvenOrderRefutation.claim`, `D5.S0.Certificates.MercaResidueSumEvenOrderRefutation.result`
- Exact `claim` statement as read:

```lean
def claim : Prop :=
  ∀ a m : ℕ, 0 < a → 0 < m → Nat.Coprime a m → Nat.Coprime (a - 1) m →
    Even (orderOf (a : ZMod m)) →
      2 * residueSum m a = m * orderOf (a : ZMod m)
```
- Exact result declaration: `theorem result : ¬ claim`
- Scope: The theorem refutes the ordinary residue-sum conjecture at `(a,m)=(2,15)`; the source defines `residueSum` as the ordinary least-nonnegative-remainder sum.

## `D5/S3/Arith/Congruence/MercaLiftedResidueSumPrimeOrder.lean`

- Immutable source URL: https://github.com/the-omega-institute/trureturing/blob/434cd5ce5a33609c7d2ecd2d450931460a8d1858/D5/S3/Arith/Congruence/MercaLiftedResidueSumPrimeOrder.lean
- GitHub API URL: https://api.github.com/repos/the-omega-institute/trureturing/contents/D5/S3/Arith/Congruence/MercaLiftedResidueSumPrimeOrder.lean?ref=434cd5ce5a33609c7d2ecd2d450931460a8d1858
- SHA-256 of raw source read via `gh api`: `b3d81011a2626bdd905306071e50583801313ff7bbe471aac3af0b6934aabe56`
- Namespace: `D5.S3.Arith.Congruence.MercaLiftedResidueSumPrimeOrder`
- Exact declarations: `D5.S3.Arith.Congruence.MercaLiftedResidueSumPrimeOrder.claim`, `D5.S3.Arith.Congruence.MercaLiftedResidueSumPrimeOrder.result`
- Exact `claim` statement as read:

```lean
def claim : Prop := ∀ a m : ℕ, 0 < a → m.Prime → Nat.Coprime a m →
  Even (orderOf (a : ZMod m)) → liftedSum m a = m * orderOf (a : ZMod m)
```
- Exact result declaration: `theorem result : claim`
- Scope: The theorem proves the lifted identity, with summand `(2*a^i + m) % (2*m)` and prime modulus `m`; it is distinct from the ordinary residue-sum identity.

The source hashes and declarations above are provenance records, not a claim that these two files formalize the new quartic, class-number, or sextic arguments in the manuscript.
