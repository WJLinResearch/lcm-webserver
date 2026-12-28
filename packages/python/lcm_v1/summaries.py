"""Display summaries of existing LCM ranks; never loads a reference catalog.

Repeated appearances across correlated fingerprints are descriptive, not
independent evidence or a probability. No scores, QC or reference sets change.
"""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def family(configuration):
    base = configuration.split('|')[0]
    if base == 'S1': return 'Species'
    if base == 'S2': return 'Molecular species'
    if base in ('C1', 'C2'): return 'Class'
    return 'Sum chains' if base.startswith('sum-') else 'Individual chains'


def representation(configuration):
    return {'abundance':'Amount', 'study':'Full-panel Percentage',
            'matched':'Shared-panel Percentage', 'response':'Response'}.get(configuration.split('|')[-1], configuration)


def entries_from_results(value):
    """Accept an existing job, analysis result, entry list or cached Atlas ranks."""
    if isinstance(value, dict) and 'results' in value and isinstance(value['results'], dict):
        return [dict(configuration=c, data=d, query_profile_id=value.get('query_profile_id')) for c,d in value['results'].items()]
    if isinstance(value, dict) and 'analyses' in value: value=value['analyses']
    if isinstance(value, dict): value=[value]
    out=[]
    for item in value:
        data=item.get('data', item)
        if data.get('context_results') is not None:
            out.extend(entries_from_results(data['context_results']));continue
        if data.get('configuration_results') is not None:
            for cid,result in data['configuration_results'].items():
                out.append(dict(item, configuration=cid, data=result))
            continue
        out.append(dict(item, configuration=item.get('configuration') or data.get('configuration'), data=data if 'data' not in item else item['data']))
    return out


def _rows(entry):
    data=entry.get('data') or {}
    return data.get('profile_rankings', data.get('rows', data.get('rankings', [])))


def _id(row): return row.get('reference_id') or row.get('target') or row.get('id')


def candidate_summary(results, k=10, unit='gene'):
    """Return the same H/N, M/N and H/M counts used by the website.

    N: fingerprints with a successful ranking in this biological context.
    M: those fingerprints with a rank for this candidate.
    H: those fingerprints placing this candidate in the requested Top k.
    Pass one organism/direction/reference context at a time.
    """
    if k not in (1,3,5,10): raise ValueError('k must be 1, 3, 5 or 10')
    if unit not in ('gene','profile'): raise ValueError('unit must be gene or profile')
    entries=entries_from_results(results)
    contexts={(str(e.get('species') or e.get('options',{}).get('species') or ''),
               e.get('direction') or e.get('options',{}).get('direction') or '',
               e.get('reference_mode') or (e.get('data') or {}).get('reference_mode') or e.get('options',{}).get('reference_mode') or '') for e in entries}
    if len(contexts)>1: raise ValueError('Summarize one organism/direction/reference context at a time')
    def is_profile(e): return 'rows' in (e.get('data') or {}) or 'profile_rankings' in (e.get('data') or {})
    usable=[e for e in entries if e.get('data') and is_profile(e)==(unit=='profile') and any(_finite(r.get('rank')) for r in _rows(e))]
    ids={_id(r) for e in entries for r in _rows(e) if _id(r)}
    ids.update(p['target'] for e in entries for p in (e.get('data') or {}).get('pairs',[]) if p.get('target'))
    primary=next((e for e in usable if e['configuration']=='S1|abundance'),{})
    names={_id(r): r.get('profile') or r.get('label') or r.get('target') or _id(r) for e in entries for r in _rows(e)}
    result=[]
    for target in ids:
        eligible=[e for e in usable if any(_id(r)==target and _finite(r.get('rank')) for r in _rows(e))]
        hits=[e for e in eligible if any(_id(r)==target and _finite(r.get('rank')) and r['rank']<=k for r in _rows(e))]
        n,m,h=len(usable),len(eligible),len(hits)
        primary_rank=next((r.get('rank') for r in _rows(primary) if _id(r)==target),None)
        ranks=[r['rank'] for e in eligible for r in _rows(e) if _id(r)==target and _finite(r.get('rank'))]
        families={f:dict(N=sum(family(e['configuration'])==f for e in usable), M=sum(family(e['configuration'])==f for e in eligible), H=sum(family(e['configuration'])==f for e in hits)) for f in ('Species','Molecular species','Class','Sum chains','Individual chains')}
        result.append(dict(target=target,candidate_label=names.get(target,target),K=k,N=n,M=m,H=h,
                           analyzed_fingerprints=n,scored_fingerprints=m,top_k_appearances=h,
                           overall_recurrence=h/n if n else None,scoreable_coverage=m/n if n else None,
                           conditional_recurrence=h/m if m else None,species_amount_rank=primary_rank,
                           best_rank=min(ranks) if ranks else None,families=families,descriptive_only=True))
    return sorted(result,key=lambda r:(r['species_amount_rank'] if _finite(r['species_amount_rank']) else math.inf,r['target']))


def fingerprint_summary(results):
    """One concise row per existing fingerprint, with one top candidate."""
    result=[]
    for entry in entries_from_results(results):
        cid=entry.get('configuration')
        if not cid: continue
        rows=_rows(entry);top=next((r for r in rows if _finite(r.get('score'))),None)
        data=entry.get('data') or {}
        status='Analysis failed' if entry.get('error') else 'Scored' if top else 'Unscoreable' if data and rows else entry.get('execution_status','Not analyzed')
        result.append(dict(configuration=cid,family=family(cid),fingerprint=representation(cid),
                           top_candidate=_id(top) if top else None,top_label=(top.get('profile') or top.get('label') or top.get('target') or _id(top)) if top else None,
                           top_score=top.get('score') if top else None,
                           scored_candidates=sum(_finite(r.get('score')) for r in rows),
                           QC=data.get('QC',{}).get('status','unknown'),status=status))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True);p.add_argument('--output',required=True)
    p.add_argument('--mode',choices=('fingerprints','candidates'),default='candidates')
    p.add_argument('--unit',choices=('gene','profile'),default='gene');p.add_argument('--top-k',type=int,default=10)
    a=p.parse_args();value=json.loads(Path(a.input).read_text())
    result=fingerprint_summary(value) if a.mode=='fingerprints' else candidate_summary(value,a.top_k,a.unit)
    Path(a.output).write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)+'\n')

if __name__=='__main__': main()
