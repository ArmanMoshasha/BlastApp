import streamlit as st
import requests
import time
from xml.etree import ElementTree as ET

st.set_page_config(page_title="BLAST Sequence Search", layout="wide")

st.title("🔬 NCBI BLAST Sequence Search")
st.markdown("Query the NCBI BLAST database with your DNA sequences")

# Sidebar for settings
st.sidebar.header("Settings")
blast_program = st.sidebar.selectbox(
    "Select BLAST Program",
    ["blastn", "blastx", "blastp", "tblastn", "tblastx"],
    help="blastn: nucleotide-nucleotide, blastx: translated nucleotide-protein"
)

database = st.sidebar.selectbox(
    "Select Database",
    ["nt", "nr", "refseq_genomic"],
    help="nt: nucleotide, nr: non-redundant protein, refseq_genomic: RefSeq genomic"
)

max_results = st.sidebar.number_input(
    "Max Results to Display",
    min_value=1,
    max_value=100,
    value=10
)

# Main content area
col1, col2 = st.columns([2, 1])

with col1:
    st.subheader("Input Sequence")
    sequence_input = st.text_area(
        "Paste your DNA/Protein sequence here (FASTA or raw)",
        height=200,
        placeholder="Example:\n>seq1\nATGCATGCAT...",
        label_visibility="collapsed"
    )

with col2:
    st.subheader("Input Info")
    if sequence_input:
        # Count sequence length (excluding header and whitespace)
        seq_lines = [line.strip() for line in sequence_input.split('\n') if line.strip() and not line.startswith('>')]
        seq_clean = ''.join(seq_lines)
        st.metric("Sequence Length", f"{len(seq_clean)} bp")
        st.metric("Database", database)
        st.metric("Program", blast_program)

# Submit button
submit_button = st.button("🚀 Submit BLAST Query", use_container_width=True, type="primary")

if submit_button:
    if not sequence_input.strip():
        st.error("❌ Please enter a sequence")
    else:
        st.info("⏳ Submitting query to NCBI BLAST... This may take a minute or more.")
        
        try:
            # Submit BLAST request
            url = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
            
            params = {
                "QUERY": sequence_input,
                "PROGRAM": blast_program,
                "DATABASE": database,
                "ALIGNMENTS": max_results,
                "FORMAT_TYPE": "XML",
                "CMD": "Put"
            }
            
            st.info("📤 Sending query to NCBI...")
            response = requests.post(url, data=params, timeout=30)
            response.raise_for_status()
            
            # Extract RID (Request ID) from response
            rid = None
            for line in response.text.split('\n'):
                if 'RID' in line and '=' in line:
                    rid = line.split('=')[1].strip()
                    break
            
            if not rid:
                st.error("❌ Failed to get request ID from NCBI")
                st.stop()
            
            st.success(f"✅ Query submitted. Request ID: {rid}")
            st.info("⏳ Waiting for results (this can take several minutes)...")
            
            # Poll for results
            max_wait_time = 300  # 5 minutes
            poll_interval = 5  # seconds
            elapsed = 0
            status_placeholder = st.empty()
            progress_bar = st.progress(0)
            
            while elapsed < max_wait_time:
                check_url = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
                check_params = {
                    "RID": rid,
                    "CMD": "Get",
                    "FORMAT_TYPE": "XML"
                }
                
                check_response = requests.get(check_url, params=check_params, timeout=30)
                
                if "Status=READY" in check_response.text or "Status=Done" in check_response.text:
                    st.success("✅ Results ready!")
                    break
                elif "Status=PENDING" in check_response.text:
                    elapsed += poll_interval
                    status_placeholder.info(f"⏳ Still waiting... ({elapsed}s elapsed)")
                    progress_bar.progress(min(elapsed / max_wait_time, 0.99))
                    time.sleep(poll_interval)
                else:
                    st.warning("⚠️ Unexpected status, retrying...")
                    time.sleep(poll_interval)
                    elapsed += poll_interval
            
            if elapsed >= max_wait_time:
                st.error(f"❌ Query timeout after {max_wait_time} seconds. Your request ID: {rid}")
                st.info("You can check results later using the Request ID.")
                st.stop()
            
            # Get final results
            result_url = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
            result_params = {
                "RID": rid,
                "CMD": "Get",
                "FORMAT_TYPE": "XML"
            }
            
            final_response = requests.get(result_url, params=result_params, timeout=30)
            
            # Parse XML results
            try:
                root = ET.fromstring(final_response.text)
            except ET.ParseError:
                st.error("❌ Failed to parse BLAST results")
                st.code(final_response.text[:500])
                st.stop()
            
            # Display results
            st.divider()
            st.subheader("📊 BLAST Results")
            
            # Get BlastOutput statistics
            blast_output = root.find('BlastOutput')
            if blast_output is not None:
                query_len = blast_output.findtext('query-len')
                program = blast_output.findtext('program')
                database_name = blast_output.findtext('database')
                
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Program Used", program or "N/A")
                with col2:
                    st.metric("Query Length", query_len or "N/A")
                with col3:
                    st.metric("Database", database_name or "N/A")
            
            # Process hits
            st.subheader("Hits")
            iterations = root.findall('.//Iteration')
            
            if not iterations:
                st.warning("⚠️ No results found")
            else:
                hit_count = 0
                for iteration in iterations:
                    hits = iteration.findall('Hit')
                    
                    if not hits:
                        st.info("No significant matches found")
                        continue
                    
                    for hit in hits[:max_results]:
                        hit_count += 1
                        hit_id = hit.findtext('Hit_id')
                        hit_def = hit.findtext('Hit_def')
                        hit_len = hit.findtext('Hit_len')
                        
                        with st.expander(f"Hit {hit_count}: {hit_def[:80]}...", expanded=(hit_count == 1)):
                            st.write(f"**Accession:** {hit_id}")
                            st.write(f"**Length:** {hit_len} bp")
                            
                            hsps = hit.findall('Hsp')
                            for hsp_idx, hsp in enumerate(hsps, 1):
                                st.write(f"**HSP {hsp_idx}:**")
                                
                                evalue = hsp.findtext('Hsp_evalue')
                                bit_score = hsp.findtext('Hsp_bit-score')
                                score = hsp.findtext('Hsp_score')
                                identity = hsp.findtext('Hsp_identity')
                                align_len = hsp.findtext('Hsp_align-len')
                                
                                metric_cols = st.columns(4)
                                with metric_cols[0]:
                                    st.metric("E-value", evalue or "N/A")
                                with metric_cols[1]:
                                    st.metric("Bit Score", bit_score or "N/A")
                                with metric_cols[2]:
                                    st.metric("Score", score or "N/A")
                                with metric_cols[3]:
                                    if identity and align_len:
                                        pct = (float(identity) / float(align_len) * 100) if float(align_len) > 0 else 0
                                        st.metric("Identity", f"{pct:.1f}%")
                                
                                # Display alignment
                                qseq = hsp.findtext('Hsp_qseq')
                                midline = hsp.findtext('Hsp_midline')
                                hseq = hsp.findtext('Hsp_hseq')
                                
                                if qseq and hseq:
                                    st.write("**Alignment:**")
                                    alignment_text = f"Query:  {qseq[:100]}\n{midline[:100] if midline else ''}\nHit:    {hseq[:100]}"
                                    st.code(alignment_text, language="text")
            
            st.success(f"✅ Displayed {min(hit_count, max_results)} results")
            
        except requests.exceptions.Timeout:
            st.error("❌ Request timeout. NCBI BLAST server is not responding.")
        except requests.exceptions.RequestException as e:
            st.error(f"❌ Network error: {e}")
        except Exception as e:
            st.error(f"❌ Error: {str(e)}")
            st.info("Please check your sequence format and try again.")

# Footer
st.divider()
st.markdown("""
### About
This app uses the **NCBI BLAST API** (via URL submission) to search your sequences against the NCBI databases.

- **blastn**: DNA-to-DNA search (for DNA sequences)
- **blastx**: Translated DNA-to-Protein search
- **blastp**: Protein-to-Protein search
- **tblastn**: Protein-to-Translated DNA search
- **tblastx**: Translated DNA-to-Translated DNA search

*Note: BLAST queries may take several minutes to complete depending on sequence length and server load.*
""")
