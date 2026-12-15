"""Stage 0 of the TCGA-BLCA pilot: choose up to 3 candidate axial CT series per patient and download them.

Candidates skip scouts, reformats, chest/lung-only and other non-diagnostic series, and favour
contrast-enhanced abdomen/pelvis series with many slices (more likely to cover the bladder).
Data come from the NCI Imaging Data Commons (open access, no login).
"""
import argparse

from idc_index import IDCClient

EXCLUDE = (r"SCOUT|LOCALI|TOPOGRAM|SURVIEW|COR|SAG|LUNG|CHEST|SMART|PREP|3D|MIP|DOSE|BONE|TEST|"
           r"MONITOR|BOLUS|THORAX|HEAD|MPR|LIVER")
PREFER = r"PORTAL|POST|VENOUS|C-A-P|ABD|PELV|AXIAL|SOFT|BODY|APPLIED"
AVOID = r"PRE |PRE-|DELAY|NON"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, help="candidates CSV to write")
    ap.add_argument("--dicom", help="if given, download the candidate series here")
    args = ap.parse_args()

    client = IDCClient()
    df = client.sql_query("""SELECT PatientID, SeriesInstanceUID, SeriesDescription, instanceCount, series_size_MB
                             FROM index WHERE collection_id = 'tcga_blca' AND Modality = 'CT'""")
    desc = df.SeriesDescription.fillna("").str.upper()
    ok = df[~desc.str.contains(EXCLUDE) & df.instanceCount.between(40, 900)].copy()
    d = ok.SeriesDescription.fillna("").str.upper()
    ok["pref"] = (d.str.contains(PREFER).astype(int) - d.str.contains(AVOID).astype(int)
                  + d.str.contains("PEL").astype(int))
    ok = ok.sort_values(["PatientID", "pref", "instanceCount"], ascending=[True, False, False])
    cand = ok.groupby("PatientID").head(3).copy()
    cand["rank"] = cand.groupby("PatientID").cumcount()
    cand.to_csv(args.out, index=False)
    print(f"{cand.PatientID.nunique()} patients, {len(cand)} series, {cand.series_size_MB.sum() / 1024:.1f} GB")
    if args.dicom:
        client.download_from_selection(seriesInstanceUID=list(cand.SeriesInstanceUID), downloadDir=args.dicom,
                                       dirTemplate="%PatientID/%SeriesInstanceUID", quiet=True)


if __name__ == "__main__":
    main()
