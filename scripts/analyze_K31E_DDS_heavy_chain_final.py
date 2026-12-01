#!/usr/bin/env python3
import argparse, csv, gzip, glob, json, math
from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import fisher_exact, beta
try:
    from statsmodels.stats.contingency_tables import StratifiedTable
except Exception:
    StratifiedTable = None

ANCHOR = 'NIGSKS'
K_OFFSET = 4
VITT_IGHV = {'IGHV3-7','IGHV5-51','IGHV2-26','IGHV3-30','IGHV7-4-1'}


def parse_meta(line):
    try:
        return json.loads(line.strip().strip('"').replace('""','"'))
    except Exception:
        return {}

def first_call(x):
    return (x or '').split(',')[0].strip()

def base_gene(x):
    return first_call(x).split('*')[0]

def allele(x):
    x = first_call(x)
    return x.split('*',1)[1] if '*' in x else ''

def direct_dds(row):
    return (row.get('cdr2_aa_light','') or '').strip() == 'DDS'

def aligned_k31e(row):
    germ = (row.get('v_germline_alignment_aa_light','') or '').strip()
    seq  = (row.get('v_sequence_alignment_aa_light','') or '').strip()
    p = germ.find(ANCHOR)
    if p < 0:
        return False, 'ANCHOR_FAIL'
    kpos = p + K_OFFSET
    if kpos >= len(germ) or kpos >= len(seq):
        return False, 'RANGE_FAIL'
    if germ[kpos] != 'K':
        return False, 'GERMLINE_NOT_K'
    return seq[kpos] == 'E', 'OK'

def cp_ci(k,n,alpha=.05):
    if n == 0: return (math.nan, math.nan)
    lo = 0.0 if k == 0 else beta.ppf(alpha/2, k, n-k+1)
    hi = 1.0 if k == n else beta.ppf(1-alpha/2, k+1, n-k)
    return lo, hi

def feature_flags(r):
    hv = base_gene(r.get('v_call_heavy',''))
    hj = base_gene(r.get('j_call_heavy',''))
    h3 = (r.get('cdr3_aa_heavy','') or '').strip()
    de = h3.count('D') + h3.count('E')
    a = hv in VITT_IGHV
    b = hj == 'IGHJ3'
    c = de >= 3
    return {
        'IGHJ3': b,
        'VITT_IGHV': a,
        'ACIDIC_HCDR3': c,
        'VITT_IGHV+IGHJ3': a and b,
        'VITT_IGHV+ACIDIC_HCDR3': a and c,
        'IGHJ3+ACIDIC_HCDR3': b and c,
        'ALL_THREE': a and b and c,
    }, hv, hj, h3, de

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('input_dir', help='directory containing the 91 paired OAS csv.gz files')
    ap.add_argument('--outdir', default='K31E_DDS_heavy_chain_final')
    args=ap.parse_args()
    out=Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    paths=sorted(glob.glob(str(Path(args.input_dir)/'*.csv.gz')))
    if not paths: raise SystemExit('No *.csv.gz files found in '+args.input_dir)

    records=[]; qc=Counter()
    for path in paths:
        with gzip.open(path,'rt',newline='') as fh:
            meta=parse_meta(next(fh))
            rd=csv.DictReader(fh)
            for row in rd:
                qc['total_pairs'] += 1
                if base_gene(row.get('v_call_light','')) != 'IGLV3-21': continue
                qc['iglv321'] += 1
                k31e,status=aligned_k31e(row); qc['k31_'+status]+=1
                rec={
                    'file':Path(path).name,
                    'study':meta.get('Author',''), 'donor':meta.get('Subject',''),
                    'compartment':meta.get('BType',''),
                    'v_call_light':first_call(row.get('v_call_light','')),
                    'light_allele':allele(row.get('v_call_light','')),
                    'cdr3_aa_light':(row.get('cdr3_aa_light','') or '').strip(),
                    'cdr2_aa_light':(row.get('cdr2_aa_light','') or '').strip(),
                    'k31e':k31e, 'dds':direct_dds(row),
                    'sequence_id_light':row.get('sequence_id_light',''),
                    'sequence_id_heavy':row.get('sequence_id_heavy',''),
                    'v_call_heavy':first_call(row.get('v_call_heavy','')),
                    'j_call_heavy':first_call(row.get('j_call_heavy','')),
                    'cdr3_aa_heavy':(row.get('cdr3_aa_heavy','') or '').strip(),
                }
                flags,hv,hj,h3,de=feature_flags(row)
                rec.update(flags); rec['IGHV_gene']=hv; rec['IGHJ_gene']=hj
                rec['D_count']=h3.count('D'); rec['E_count']=h3.count('E'); rec['DE_count']=de
                records.append(rec)

    cases=[r for r in records if r['k31e'] and r['dds']]
    case_strata=Counter((r['study'],r['donor'],r['compartment']) for r in cases)
    background=[r for r in records if (r['study'],r['donor'],r['compartment']) in case_strata and not (r['k31e'] and r['dds'])]

    # provenance
    prov=Counter((r['study'],r['donor'],r['compartment'],r['light_allele']) for r in cases)
    with (out/'K31E_DDS_provenance.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['study','donor','compartment','IGLV3-21_allele','n'])
        for key,n in sorted(prov.items()): w.writerow([*key,n])

    # per receptor
    fields=['file','study','donor','compartment','sequence_id_light','sequence_id_heavy','v_call_light','light_allele','cdr3_aa_light','cdr2_aa_light','v_call_heavy','j_call_heavy','IGHV_gene','IGHJ_gene','cdr3_aa_heavy','D_count','E_count','DE_count','IGHJ3','VITT_IGHV','ACIDIC_HCDR3','VITT_IGHV+IGHJ3','VITT_IGHV+ACIDIC_HCDR3','IGHJ3+ACIDIC_HCDR3','ALL_THREE']
    with (out/'K31E_DDS_52_receptors.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(cases)

    # stats
    feature_names=['IGHJ3','VITT_IGHV','ACIDIC_HCDR3','VITT_IGHV+IGHJ3','VITT_IGHV+ACIDIC_HCDR3','IGHJ3+ACIDIC_HCDR3','ALL_THREE']
    stats=[]
    for feat in feature_names:
        a=sum(bool(r[feat]) for r in cases); b=len(cases)-a
        c=sum(bool(r[feat]) for r in background); d=len(background)-c
        OR,p=fisher_exact([[a,b],[c,d]],alternative='two-sided')
        lo,hi=cp_ci(a,len(cases))
        tables=[]; strata_used=0
        for st in sorted(case_strata):
            cs=[r for r in cases if (r['study'],r['donor'],r['compartment'])==st]
            bg=[r for r in background if (r['study'],r['donor'],r['compartment'])==st]
            aa=sum(bool(r[feat]) for r in cs); bb=len(cs)-aa
            cc=sum(bool(r[feat]) for r in bg); dd=len(bg)-cc
            if len(cs)>0 and len(bg)>0:
                tables.append([[aa,bb],[cc,dd]]); strata_used += 1
        mh_or=mh_p=math.nan
        if StratifiedTable is not None and tables:
            import numpy as np
            arr=np.array(tables,dtype=float).transpose(1,2,0)
            try:
                stt=StratifiedTable(arr, shift_zeros=False)
                mh_or=float(stt.oddsratio_pooled)
                mh_p=float(stt.test_null_odds().pvalue)
            except Exception as e:
                qc['MH_ERROR_'+feat]=str(e)
        stats.append([feat,a,len(cases),100*a/len(cases) if cases else math.nan,100*lo,100*hi,c,len(background),100*c/len(background) if background else math.nan,OR,p,mh_or,mh_p,strata_used])
    with (out/'K31E_DDS_heavy_chain_stats.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['feature','case_n','case_N','case_pct','case_CI95_lo_pct','case_CI95_hi_pct','background_n','background_N','background_pct','pooled_OR','Fisher_p','MH_OR','MH_p','MH_strata'])
        w.writerows(stats)

    # stratum 2x2 audit
    with (out/'K31E_DDS_stratum_tables.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['feature','study','donor','compartment','case_pos','case_neg','bg_pos','bg_neg'])
        for feat in feature_names:
            for st in sorted(case_strata):
                cs=[r for r in cases if (r['study'],r['donor'],r['compartment'])==st]
                bg=[r for r in background if (r['study'],r['donor'],r['compartment'])==st]
                aa=sum(bool(r[feat]) for r in cs); cc=sum(bool(r[feat]) for r in bg)
                w.writerow([feat,*st,aa,len(cs)-aa,cc,len(bg)-cc])

    # Phad D2 *01 exact
    p01=[r for r in records if r['study']=='Phad et al., 2022' and r['donor']=='Donor-2' and r['light_allele']=='01' and r['compartment'] in {'Memory-B-Cells','Plasma-B-Cells'}]
    p01_rows=[]
    by={}
    for comp in ['Memory-B-Cells','Plasma-B-Cells']:
        rr=[r for r in p01 if r['compartment']==comp]; k=sum(r['k31e'] for r in rr); n=len(rr); lo,hi=cp_ci(k,n)
        by[comp]=(k,n); p01_rows.append([comp,k,n,100*k/n if n else math.nan,100*lo,100*hi])
    (km,nm)=by['Memory-B-Cells']; (kp,np_)=by['Plasma-B-Cells']
    or01,p01p=fisher_exact([[km,nm-km],[kp,np_-kp]]) if nm and np_ else (math.nan,math.nan)
    with (out/'Phad_D2_IGLV321_01_K31E.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['compartment','K31E_n','N','pct','CI95_lo_pct','CI95_hi_pct']); w.writerows(p01_rows); w.writerow([]); w.writerow(['Fisher_OR_memory_vs_plasma',or01]); w.writerow(['Fisher_p',p01p])

    # summary
    cdr=Counter(r['cdr3_aa_light'] for r in cases)
    unsorted=sum(r['compartment']=='Unsorted-B-Cells' for r in cases)
    with (out/'K31E_DDS_heavy_chain_summary.txt').open('w') as f:
        f.write(f'files={len(paths)}\n')
        f.write(f'total_pairs={qc["total_pairs"]}\nIGLV3-21={qc["iglv321"]}\n')
        f.write(f'direct_K31E_DDS_cases={len(cases)}\n')
        f.write(f'distinct_case_CDRL3={len(cdr)}\nmax_case_CDRL3_recurrence={max(cdr.values()) if cdr else 0}\n')
        f.write(f'unsorted_cases={unsorted}\nsorted_cases={len(cases)-unsorted}\n')
        f.write(f'matched_background_N={len(background)}\n')
        f.write('\nPROVENANCE\n')
        for key,n in sorted(prov.items()): f.write(' | '.join(key)+f' | n={n}\n')
        f.write('\nFEATURE STATS\n')
        for x in stats: f.write('\t'.join(map(str,x))+'\n')
        f.write('\nPHAD D2 *01\n')
        for x in p01_rows: f.write('\t'.join(map(str,x))+'\n')
        f.write(f'Fisher OR memory_vs_plasma={or01}; p={p01p}\n')
        f.write('\nQC\n')
        for k,v in sorted(qc.items(), key=lambda z:str(z[0])): f.write(f'{k}={v}\n')

    print((out/'K31E_DDS_heavy_chain_summary.txt').read_text())
    if len(cases) != 52:
        print(f'WARNING: expected 52 direct K31E+DDS cases, observed {len(cases)}')

if __name__=='__main__': main()
