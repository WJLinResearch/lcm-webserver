# LCM local analysis and protected Atlas retrieval

Scientific engine: `1.1.0.dev1+response1`. Python candidate distribution: `1.1.0rc1`. R candidate: `1.1.0`.

User-owned input preparation, fingerprints, pairwise comparisons with user-owned references, and existing-result summaries can run locally without an Atlas catalog or network connection. Atlas-associated retrieval uses `LCMClient` / `lcm_analyze_api` against the protected service. R local helpers call the same installed Python engine (`LCM_PYTHON`); they do not implement a separate scoring method.

| Operation | Python | R | Execution |
|---|---|---|---|
| Input preparation | `prepare_input(text, options)` | `lcm_prepare_input(path, options)` | Local, no Atlas/QC/ranking |
| Fingerprint | `core.make_view(prepared, base, mode)` | `lcm_fingerprint_local(path, configuration, options)` | Local; shared-panel percentage requires a pair |
| Own-reference pair comparison | `core.compare_profiles(query, reference, configuration)` | `lcm_compare_local(query_path, reference_path, ...)` | Local, fixed engine support/cosine; no gene aggregation |
| Result statistics | `summaries.fingerprint_summary`, `candidate_summary` | `lcm_fingerprint_summary`, `lcm_candidate_summary` | Local, existing results only |
| Atlas gene retrieval | `LCMClient(url).analyze(text, options)` | `lcm_analyze_api(path, url, options)` | Cloud Run API; common rate/concurrency limits |
| Full engine with a controlled catalog | `LCM(authorized_catalog)` | `lcm_analyze(path, authorized_catalog, options)` | Local only for independently authorized, matching version-pinned catalog holders |

## Python local example

```python
from pathlib import Path
from lcm_v1 import prepare_input
from lcm_v1.core import make_view, compare_profiles
q, mapping, verified = prepare_input(Path('query.csv').read_text(), {'input_mode': 'log2FC'})
r, _, _ = prepare_input(Path('own_reference.csv').read_text(), {'input_mode': 'log2FC'})
v = make_view(q, 'S1', 'abundance')
pair = compare_profiles(q, r, 'S1|abundance')
```

These functions do not run biological QC or search the Atlas. Users must establish compatible organism, perturbation direction and measurement scale for their own reference collections. Retain each pair's status and shared count, including unscorable comparisons. For multiple owned references, apply the same pair comparator to each; this is not the validated Atlas source-balanced gene-ranking/RRF workflow. Shared-panel Percentage is pair-specific and has no standalone global percentage vector.

## R local example

```r
library(LCMresearch)
Sys.setenv(LCM_PYTHON='/path/to/python-with-lcm')
fingerprint <- lcm_fingerprint_local('query.csv')
pair <- lcm_compare_local('query.csv', 'own_reference.csv')
```

## Protected API and existing custom options

```python
from lcm_v1 import LCMClient
result = LCMClient('https://YOUR_AUTHORIZED_LCM_HOST').analyze(
    Path('query.csv').read_text(),
    {'input_mode':'log2FC', 'species':'9606', 'direction':'LOF',
     'reference_mode':'formal', 'configuration':'S1|abundance'})
```

```r
result <- lcm_analyze_api('query.csv', 'https://YOUR_AUTHORIZED_LCM_HOST',
  options=list(input_mode='log2FC',species='9606',direction='LOF',
               reference_mode='formal',configuration='S1|abundance'))
```

Existing programmatic options include declared measurement scale/input format, treatment/control columns, paired biological-unit metadata, query-source exclusion, organism, LOF/GOF, reference tier and configuration. The existing integrated engine additionally accepts its documented configuration/family selection and family weights with Standard references. Defaults and registered QC, coverage, overlap and cosine criteria are unchanged; arbitrary replacement thresholds or similarity algorithms are not supported by these clients. The QC seed offset remains an existing programmatic replay setting; the web uses zero.

The synchronous clients make one request and expose HTTP errors; they do not automatically retry an analysis. Repeating `/api/analyze` is a new synchronous submission. For resumable work, use the existing private job API with a stable creation idempotency key, bearer token, expected index and request ID; the server retains committed results and prevents duplicate execution of the same job step. Keep job tokens private. Python, R and Web share the same service limits. Global deduplication of separately created jobs or arbitrary synchronous submissions is not claimed.

## Result summaries and limits

Use one organism, direction and reference tier per summary. Top-K appearances, scoreable configurations and successfully ranked configurations retain H/M/N definitions. Family filters affect presentation, while full CSV exports retain all results. Counts across correlated fingerprints are descriptive, not independent evidence or probabilities.

The public distribution contains no Atlas numeric catalog, complete Atlas vectors, source sample matrices, private jobs or credentials. A user-supplied arbitrary catalog is not accepted by the version-pinned `LCM` loader. A new custom-database gene-ranking/RRF system and arbitrary QC/overlap thresholds are outside this revision. Local helpers do not infer biological QC pass.
