
import requests, time, re, math
import numpy as np, pandas as pd
OUT="/workspace/abr-fabi-q1"
S=requests.Session(); S.headers.update({"Accept":"application/json"})
def fj(url, params=None):
    for a in range(5):
        try:
            r=S.get(url, params=params, timeout=60)
            if r.status_code==200: return r.json()
        except Exception as e: pass
        time.sleep(2**a)
    raise RuntimeError(url)
p=pd.read_csv(f"{OUT}/chembl_fabi_paired_ic50_mic.csv")
ids=p.molecule_chembl_id.tolist()
rows=[]
for i in range(0,len(ids),40):
    b=ids[i:i+40]; off=0
    while True:
        d=fj("https://www.ebi.ac.uk/chembl/api/data/activity.json",{"molecule_chembl_id__in":",".join(b),"standard_type":"MIC","limit":500,"offset":off})
        for a in d["activities"]:
            org=(a.get("assay_organism") or "")+" "+(a.get("target_organism") or "")+" "+(a.get("target_pref_name") or "")
            if "staphylococcus aureus" in org.lower() or "s. aureus" in (a.get("assay_description") or "").lower():
                rows.append({k:a.get(k) for k in ["activity_id","molecule_chembl_id","standard_relation","standard_value","standard_units","assay_chembl_id","assay_description","document_chembl_id","document_year","data_validity_comment"]})
        if not d["page_meta"].get("next"): break
        off+=500
m=pd.DataFrame(rows)
aid=sorted(m.assay_chembl_id.dropna().unique())
meta={}
for i in range(0,len(aid),50):
    d=fj("https://www.ebi.ac.uk/chembl/api/data/assay.json",{"assay_chembl_id__in":",".join(aid[i:i+50]),"limit":100})
    for a in d["assays"]:
        meta[a["assay_chembl_id"]]=(a.get("assay_strain") or "", a.get("description") or "")
m["assay_strain"]=m.assay_chembl_id.map(lambda x: meta.get(x,("",""))[0])
m["assay_desc"]=m.assay_chembl_id.map(lambda x: meta.get(x,("",""))[1])
m.to_csv(f"{OUT}/chembl_sa_mic_records_paired.csv", index=False)
print(len(m), m.standard_relation.value_counts(dropna=False).to_dict())
print(pd.crosstab(m.standard_relation.fillna("none"), m.standard_units))
# per compound: relations among non-exact compounds
g=m.groupby("molecule_chembl_id").standard_relation.apply(lambda s: ";".join(sorted(set(str(x) for x in s))))
nonexact=p[~p.has_exact_mic].molecule_chembl_id
print(g.loc[nonexact].value_counts())
print("\nstrains:")
print(m.assay_strain.value_counts().head(40))
print("\npotent censored details:")
for mid in ["CHEMBL566043","CHEMBL566665","CHEMBL566666","CHEMBL567711"]:
    print(m[m.molecule_chembl_id==mid][["standard_relation","standard_value","standard_units","assay_strain","assay_desc"]].to_string())
