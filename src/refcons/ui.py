"""Streamlit GUI. Launch with `refcons-app`."""
import pandas as pd
import streamlit as st
from pathlib import Path

from refcons import __version__
from refcons.core import (Params, PipelineError, check_tools, discover_samples,
                          make_zip, run_batch)

st.set_page_config(page_title="refcons", layout="wide")
st.title("🧬 refcons: Reference-guided Consensus Pipeline")
st.caption(
    f"refcons v{__version__}. Point the app at the folder containing your sample folders "
    "(e.g. barcode01, barcode02). All FASTQ/FASTQ.GZ files per sample are merged, mapped to the "
    "reference, and turned into a consensus using aligned reads only. Low coverage becomes 'N'."
)

missing = check_tools()
if missing:
    st.error(f"Missing tools on PATH: {', '.join(missing)}. "
             "Install: conda install -c bioconda -c conda-forge minimap2 samtools bcftools")

parent = st.text_input("Folder containing the sample folders", placeholder="/path/to/run_folder")
pattern = st.text_input("Sample folder name pattern (regex)", value=r"^barcode\d+$",
                        help="Only matching folders are processed. Use . to take every folder.")
ref_str = st.text_input("Reference FASTA (one or more sequences)", placeholder="/path/to/reference.fasta")

samples = {}
if parent and Path(parent).is_dir():
    samples = discover_samples(Path(parent), pattern)
    if samples:
        st.success(f"Found {len(samples)} sample(s).")
    else:
        st.warning("No matching sample folders with FASTQ files found.")
elif parent:
    st.error("Folder not found.")

selected = st.multiselect("Samples to process", list(samples), default=list(samples),
                          format_func=lambda s: f"{s}  ({len(samples[s])} files)")

c1, c2, c3 = st.columns(3)
with c1:
    min_depth = st.number_input("Minimum coverage depth", 1, 100, 5)
    max_n_pct = st.number_input("Drop reference sequences with more than this % of N", 0, 100, 50)
with c2:
    min_af = st.slider("Minimum allele fraction", 0.5, 1.0, 0.8, 0.05)
    min_qual = st.number_input("Minimum variant QUAL", 0, 200, 30)
with c3:
    snps_only = st.checkbox("Call SNPs only (ignore indels)", value=True)
    threads = st.number_input("CPU threads", 1, 64, 8)
    preset = st.selectbox("minimap2 preset", ["map-ont", "lr:hq", "map-hifi", "sr"])

out_str = st.text_input("Output folder", value=str(Path(parent) / "refcons_results") if parent else "refcons_results")

if st.button("🚀 Run pipeline on selected samples", disabled=bool(missing)):
    if not selected:
        st.warning("Select at least one sample.")
    else:
        params = Params(min_depth=int(min_depth), max_n_pct=float(max_n_pct), min_af=float(min_af),
                        min_qual=float(min_qual), snps_only=snps_only, threads=int(threads), preset=preset)
        bar = st.progress(0.0)
        status = st.empty()
        log_box = st.empty()

        def progress(i, total, name):
            bar.progress(i / total if total else 1.0)
            status.info(f"Processing {name} ({i + 1}/{total})..." if name else "Finishing...")

        try:
            results = run_batch({s: samples[s] for s in selected}, Path(ref_str), Path(out_str),
                                params, log=lambda m: log_box.text(m), progress=progress)
            zip_path = make_zip(Path(out_str))
            st.session_state["refcons"] = {"results": results, "out": out_str, "zip": str(zip_path)}
            status.success("Finished.")
        except PipelineError as e:
            status.error(str(e))

if "refcons" in st.session_state:
    res = st.session_state["refcons"]
    out = Path(res["out"])
    st.header("📋 Summary")
    st.dataframe(pd.DataFrame([{
        "Sample": r.sample, "FASTQ files": r.n_files, "Mapped reads": r.mapped_reads,
        "Mapping rate": r.mapping_rate, "Sequences kept": f"{len(r.kept)}/{len(r.kept) + len(r.dropped)}",
        "Status": r.status} for r in res["results"]]), use_container_width=True, hide_index=True)

    st.header("🔍 Per-sample details")
    for r in res["results"]:
        with st.expander(f"{r.sample} - {r.status}"):
            if r.sequences:
                df = pd.DataFrame(r.sequences)
                st.bar_chart(df, x="Sequence", y="Mapped Reads", color="#2e7bcf")
                st.dataframe(df, use_container_width=True, hide_index=True)
            if r.consensus_path and Path(r.consensus_path).exists():
                st.download_button(f"⬇️ {r.sample} consensus FASTA", Path(r.consensus_path).read_bytes(),
                                   file_name=Path(r.consensus_path).name, key=f"dl_{r.sample}")

    st.header("💾 Downloads")
    comb = out / "all_samples_consensus.fasta"
    if comb.exists():
        st.download_button("⬇️ All consensus sequences (one FASTA)", comb.read_bytes(),
                           file_name=comb.name, key="dl_all")
    if Path(res["zip"]).exists():
        st.download_button("⬇️ Complete run package (ZIP)", Path(res["zip"]).read_bytes(),
                           file_name="refcons_results.zip", key="dl_zip")
    st.caption(f"All files are also saved in: {out}")
