"""Apply the source-supported INS1E metadata correction to an authorized catalogue."""
import argparse,copy
from lcm_v1.core import pc
p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--output",required=True);a=p.parse_args()
c=pc.pio.load(a.input);r=next(x for x in c["records"] if x["id"]=="islet2023|INS1E")
assert str(r["metadata"]["taxid"]) in ["10090","10116"]
for k in ["canonical_target","strict_genetic_target"]:r["metadata"][k]="10116|CERS2"
r["metadata"]["taxid"]=10116;r["target"]="10116|CERS2";r["profile"]["taxid"]="10116"
r["metadata"]["organism_correction"]={"previous_taxid":10090,"previous_target":"10090|CERS2","reason":"Original paper explicitly identifies rat pancreatic beta-cell line; SFigure2 distinct from mouse-islet SFigure1; Cellosaurus CVCL_0351","DOI":"10.1038/s41556-022-01027-2","PMID":"36543979","date":"2026-12-30","numerical_values_unchanged":True,"previous_original_target_preserved_for_provenance":r["metadata"].get("original_target")}
c["version"]="1.1.2+ins1efix1";c["scientific_engine_version"]="1.1.1+sourcefix1";c["metadata_correction"]="INS1E rat10116; numerical vectors, estimators, QC and thresholds unchanged"
assert all(str(x["metadata"]["taxid"])=="10090" for x in c["records"] if x["id"] in ["islet2023|islet","islet2023|islet_untargeted_summary"])
pc.pio.save(a.output,c)
