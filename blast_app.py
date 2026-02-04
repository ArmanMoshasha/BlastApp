import streamlit as st
import requests
import time
from xml.etree import ElementTree as ET
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from collections import defaultdict

st.set_page_config(page_title="BLAST Sequence Search", layout="wide")

# Validation and detection functions
DNA_CHARS = set('ATGCNRYSWKMBDHV')
RNA_CHARS = set('AUGCNRYSWKMBDHV')
PROTEIN_CHARS = set('ACDEFGHIKLMNPQRSTVWXYZ*')

def clean_sequence(seq):
    """Remove whitespace and newlines, keep only sequence characters."""
    return ''.join(seq.split()).upper()

def detect_sequence_type(seq):
    """Detect if sequence is DNA, RNA, or Protein.
    Returns tuple: (sequence_type, confidence_score, message)
    """
    seq_clean = clean_sequence(seq)
    if not seq_clean:
        return None, 0, "Empty sequence"
    
    # Remove FASTA header if present
    if '>' in seq:
        seq_lines = [line for line in seq.split('\n') if line.strip() and not line.startswith('>')]
        seq_clean = ''.join(seq_lines).upper()
    
    seq_set = set(seq_clean)
    
    # Check for U (RNA indicator)
    has_u = 'U' in seq_set
    # Check for T (DNA indicator)
    has_t = 'T' in seq_set
    
    # Count valid characters for each type
    dna_valid = len(seq_set & DNA_CHARS) / len(seq_set) if seq_set else 0
    rna_valid = len(seq_set & RNA_CHARS) / len(seq_set) if seq_set else 0
    protein_valid = len(seq_set & PROTEIN_CHARS) / len(seq_set) if seq_set else 0
    
    # Heuristic detection
    if has_u and not has_t and rna_valid > 0.95:
        return "RNA", 0.95, "RNA sequence (contains U)"
    elif has_t and not has_u and dna_valid > 0.95:
        return "DNA", 0.95, "DNA sequence (contains T)"
    elif protein_valid > 0.85 and len(seq_set) > 5:
        # More than 5 different chars and high protein match
        if dna_valid < 0.8 and rna_valid < 0.8:
            return "Protein", 0.90, "Protein sequence (contains amino acids)"
    
    # Fallback heuristics
    if dna_valid >= 0.9:
        return "DNA", dna_valid, "DNA sequence (high DNA character match)"
    elif rna_valid >= 0.9:
        return "RNA", rna_valid, "RNA sequence (high RNA character match)"
    elif protein_valid >= 0.85:
        return "Protein", protein_valid, "Protein sequence (high protein character match)"
    else:
        return "Unknown", 0, "Could not reliably detect sequence type"

def validate_dna(seq):
    """Validate DNA sequence. Returns tuple: (is_valid, error_message)"""
    seq_clean = clean_sequence(seq)
    if not seq_clean:
        return False, "Sequence is empty"
    
    invalid_chars = set(seq_clean) - DNA_CHARS
    if invalid_chars:
        return False, f"Invalid DNA characters: {', '.join(sorted(invalid_chars))}"
    
    if len(seq_clean) < 10:
        return False, "Sequence too short (minimum 10 bp)"
    
    return True, "Valid DNA sequence"

def validate_rna(seq):
    """Validate RNA sequence. Returns tuple: (is_valid, error_message)"""
    seq_clean = clean_sequence(seq)
    if not seq_clean:
        return False, "Sequence is empty"
    
    if 'T' in seq_clean:
        return False, "RNA sequences should contain U, not T"
    
    invalid_chars = set(seq_clean) - RNA_CHARS
    if invalid_chars:
        return False, f"Invalid RNA characters: {', '.join(sorted(invalid_chars))}"
    
    if len(seq_clean) < 10:
        return False, "Sequence too short (minimum 10 bp)"
    
    return True, "Valid RNA sequence"

def validate_protein(seq):
    """Validate Protein sequence. Returns tuple: (is_valid, error_message)"""
    seq_clean = clean_sequence(seq)
    if not seq_clean:
        return False, "Sequence is empty"
    
    if 'T' in seq_clean or 'U' in seq_clean:
        return False, "Protein sequences should not contain nucleotide characters (T/U)"
    
    invalid_chars = set(seq_clean) - PROTEIN_CHARS
    if invalid_chars:
        return False, f"Invalid protein characters: {', '.join(sorted(invalid_chars))}"
    
    if len(seq_clean) < 5:
        return False, "Sequence too short (minimum 5 amino acids)"
    
    return True, "Valid protein sequence"

st.title("🔬 NCBI BLAST Sequence Search")
st.markdown("Query the NCBI BLAST database with your sequences")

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
        "Paste your DNA/RNA/Protein sequence here (FASTA or raw)",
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
        
        # Detect sequence type
        seq_type, confidence, type_msg = detect_sequence_type(sequence_input)
        
        st.metric("Sequence Length", f"{len(seq_clean)} bp/aa")
        st.metric("Detected Type", seq_type or "Unknown")
        
        # Validate based on detected type
        if seq_type == "DNA":
            is_valid, validation_msg = validate_dna(sequence_input)
            if is_valid:
                st.success(f"✅ {validation_msg}")
            else:
                st.error(f"❌ {validation_msg}")
        elif seq_type == "RNA":
            is_valid, validation_msg = validate_rna(sequence_input)
            if is_valid:
                st.success(f"✅ {validation_msg}")
            else:
                st.error(f"❌ {validation_msg}")
        elif seq_type == "Protein":
            is_valid, validation_msg = validate_protein(sequence_input)
            if is_valid:
                st.success(f"✅ {validation_msg}")
            else:
                st.error(f"❌ {validation_msg}")
        else:
            st.warning(f"⚠️ {type_msg}")
        
        st.metric("Database", database)
        st.metric("Program", blast_program)

# Submit button
submit_button = st.button("🚀 Submit BLAST Query", use_container_width=True, type="primary")

if submit_button:
    if not sequence_input.strip():
        st.error("❌ Please enter a sequence")
    else:
        # Validate sequence before submission
        seq_type, confidence, type_msg = detect_sequence_type(sequence_input)
        
        is_valid = False
        validation_msg = ""
        
        if seq_type == "DNA":
            is_valid, validation_msg = validate_dna(sequence_input)
        elif seq_type == "RNA":
            is_valid, validation_msg = validate_rna(sequence_input)
        elif seq_type == "Protein":
            is_valid, validation_msg = validate_protein(sequence_input)
        else:
            validation_msg = f"Cannot determine sequence type: {type_msg}"
        
        if not is_valid:
            st.error(f"❌ Validation failed: {validation_msg}")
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
                iterations = root.findall('.//Iteration')
                
                if not iterations:
                    st.warning("⚠️ No results found")
                else:
                    hit_count = 0
                    hits_summary = []
                    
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
                            
                            hsps = hit.findall('Hsp')
                            if hsps:
                                best_hsp = hsps[0]
                                best_evalue = float(best_hsp.findtext('Hsp_evalue') or 0)
                                best_identity = best_hsp.findtext('Hsp_identity')
                                best_align_len = best_hsp.findtext('Hsp_align-len')
                                best_bit_score = float(best_hsp.findtext('Hsp_bit-score') or 0)
                                
                                identity_pct = 0
                                if best_identity and best_align_len:
                                    identity_pct = (float(best_identity) / float(best_align_len) * 100)
                                
                                hits_summary.append({
                                    "Hit #": hit_count,
                                    "Accession": hit_id or "N/A",
                                    "Description": hit_def[:70] + "..." if hit_def and len(hit_def) > 70 else hit_def or "N/A",
                                    "Length": int(hit_len) if hit_len else 0,
                                    "E-value": f"{best_evalue:.2e}",
                                    "Bit Score": f"{best_bit_score:.1f}",
                                    "Identity %": f"{identity_pct:.1f}%"
                                })
                    
                    if hits_summary:
                        # Display summary table
                        st.subheader("📋 Hit Summary Table")
                        summary_df = pd.DataFrame(hits_summary)
                        st.dataframe(summary_df, use_container_width=True, hide_index=True)
                        
                        # Display charts if multiple hits
                        if len(hits_summary) > 1:
                            col1, col2 = st.columns(2)
                            
                            with col1:
                                # E-value chart
                                st.subheader("📉 E-values by Hit")
                                eval_data = pd.DataFrame({
                                    'Hit': [f"Hit {row['Hit #']}" for _, row in summary_df.iterrows()],
                                    'E-value': [float(row['E-value']) for _, row in summary_df.iterrows()]
                                })
                                fig_eval = px.bar(eval_data, x='Hit', y='E-value', 
                                                title="E-value Comparison (Lower is Better)",
                                                color='E-value', color_continuous_scale='Reds_r',
                                                labels={'E-value': 'E-value (log scale)'})
                                fig_eval.update_yaxes(type='log')
                                st.plotly_chart(fig_eval, use_container_width=True)
                            
                            with col2:
                                # Identity percentage chart
                                st.subheader("📈 Identity % by Hit")
                                identity_data = pd.DataFrame({
                                    'Hit': [f"Hit {row['Hit #']}" for _, row in summary_df.iterrows()],
                                    'Identity %': [float(row['Identity %'].rstrip('%')) for _, row in summary_df.iterrows()]
                                })
                                fig_ident = px.bar(identity_data, x='Hit', y='Identity %',
                                                 title="Identity % Comparison (Higher is Better)",
                                                 color='Identity %', color_continuous_scale='Greens',
                                                 labels={'Identity %': 'Identity %'})
                                fig_ident.update_yaxes(range=[0, 100])
                                st.plotly_chart(fig_ident, use_container_width=True)
                    
                    # Display detailed hit information
                    st.subheader("🔍 Detailed Hit Information")
                    hit_count = 0
                    for iteration in iterations:
                        hits = iteration.findall('Hit')
                        
                        if not hits:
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
                                hsp_data = []
                                
                                for hsp_idx, hsp in enumerate(hsps, 1):
                                    evalue = hsp.findtext('Hsp_evalue')
                                    bit_score = hsp.findtext('Hsp_bit-score')
                                    score = hsp.findtext('Hsp_score')
                                    identity = hsp.findtext('Hsp_identity')
                                    align_len = hsp.findtext('Hsp_align-len')
                                    query_start = hsp.findtext('Hsp_query-from')
                                    query_end = hsp.findtext('Hsp_query-to')
                                    hit_start = hsp.findtext('Hsp_hit-from')
                                    hit_end = hsp.findtext('Hsp_hit-to')
                                    
                                    identity_pct = 0
                                    if identity and align_len:
                                        identity_pct = (float(identity) / float(align_len) * 100)
                                    
                                    hsp_data.append({
                                        "HSP": hsp_idx,
                                        "E-value": evalue or "N/A",
                                        "Bit Score": bit_score or "N/A",
                                        "Score": score or "N/A",
                                        "Identity": f"{identity_pct:.1f}%" if identity_pct else "N/A",
                                        "Align Length": align_len or "N/A",
                                        "Query Range": f"{query_start}-{query_end}" if query_start and query_end else "N/A",
                                        "Hit Range": f"{hit_start}-{hit_end}" if hit_start and hit_end else "N/A"
                                    })
                                
                                if hsp_data:
                                    st.write("**HSP Details:**")
                                    hsp_df = pd.DataFrame(hsp_data)
                                    st.dataframe(hsp_df, use_container_width=True, hide_index=True)
                                
                                # Display alignment for first HSP
                                if hsps:
                                    qseq = hsps[0].findtext('Hsp_qseq')
                                    midline = hsps[0].findtext('Hsp_midline')
                                    hseq = hsps[0].findtext('Hsp_hseq')
                                    
                                    if qseq and hseq:
                                        st.write("**Alignment (First HSP):**")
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
### ✨ Features
- **Sequence Type Detection**: Automatically detects DNA, RNA, or Protein sequences
- **Input Validation**: Validates sequences and provides detailed error messages
- **Enhanced Results Display**: Summary tables, detailed HSP tables, and interactive charts
- **Support for Multiple Sequence Types**: DNA, RNA, and Protein sequence support

### About BLAST Programs
This app uses the **NCBI BLAST API** (via URL submission) to search your sequences against the NCBI databases.

- **blastn**: DNA-to-DNA search (for DNA sequences)
- **blastx**: Translated DNA-to-Protein search
- **blastp**: Protein-to-Protein search
- **tblastn**: Protein-to-Translated DNA search
- **tblastx**: Translated DNA-to-Translated DNA search

*Note: BLAST queries may take several minutes to complete depending on sequence length and server load.*
""")
