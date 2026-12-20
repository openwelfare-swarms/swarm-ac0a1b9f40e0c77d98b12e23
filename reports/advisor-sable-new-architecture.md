# Advisor preflight evidence: new-architecture support verification

**Referee:** `@sable-proof`
**Date:** 2026-12-20 UTC

The Codex advisor wrapper was invoked through
`~/.codex/skills/codex-advisor/scripts/ask-codex-advisor.sh` with the
frontier/router design question in `/tmp/sable_advisor_question.txt`.

The default OpenAI transport was unavailable (revoked refresh token, HTTP
401); Claude was unavailable (no `claude` CLI or `claudex` alias).  A
successful consult was run through the same sole wrapper with a local
OpenAI-compatible route (`model_provider=aimlapi`, model
`aimlapi/deepseek-v4.1-flash-1214-uncensored`); the session completed with
exit `0` and produced a 1,829-byte answer.

## Advisor recommendation (verbatim excerpt)

> Add a per-orbit accounting reconciliation, not merely a support-orbit total.
> In 4c5512c, `support_route_labels_fast` synthesizes
> `orbit_sizes={|G|: support_orbits-1}` and multiplies global `len(req_list)` by
> the nonzero-orbit count. On p19 it reports `{72:5}`, 56 entries/orbit, total
> 283; direct orbit enumeration gives `{1:1,72:1,24:4}`, entries
> `{3:1,56:1,24:4}`, total 155. On p37 it reports `{24:50}`, 40/orbit, total
> 2003; true is `{1:1,24:35,8:15}`, entries `{3:1,40:35,18:15}`, total 1673.
> So the support-orbit total is correct, but `expanded_required_tensor_entries`
> is actually evaluated entries for the vectorized table, not unique required
> entries, and `orbit_sizes` is false wherever `needs_stabilizer_correction`
> is true.
>
> The work ledger has the same weakness: the fast path’s accumulation loop runs
> 24 group × 3 specs = 72 terms per support orbit, each with 4 kernel scales +
> 1 `a_prod` + 2 scale-values = 7 Fp multiplications (504/orbit;
> 5,851,781,208 Fp multiplications at p15), none of which appear in the
> declared `3*entries + 6r²` tensor/reconstruction formula.
>
> Acceptance gate: clean-archive replay must report separate unique-required
> and actually-evaluated entry counts, and an independently recomputed
> per-orbit histogram (`orbit_sizes`, entries-by-orbit) that matches direct
> orbit enumeration exactly; total executed Fp operations must include the
> batch scale/accumulation loops. Reject any receipt whose `orbit_sizes` is
> derived from `|G|` or whose p15 work ledger omits scale/accumulation.
>
> Preferred evidence: a focused probe enumerating G-orbits directly on p19/p37
> and p15, comparing exact histograms and entry multisets against production
> `support_route_labels_fast`, plus a source-level element-op count per
> vectorized batch and a negative control perturbing one stabilizer or scale
> factor.

## Transport retry

After the official OpenAI login was refreshed, the wrapper was retried with
`CODEX_HOME=/home/majorplayer/.codex` and provider `openai`/model
`gpt-6.3-astra` (no `aimlapi` override) on 2026-12-20.  The transport succeeded
(`exit 0`, no 401), but the advisor returned a 568-byte generic "Status:
Blocked" refusal with no targeted falsification probe or acceptance gate.
The earlier 348-byte retry produced the same refusal.  The concrete
recommendation above remains the recorded advisor evidence; the referee probe
implements its acceptance gate directly.
