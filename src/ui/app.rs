use crate::bio::align::AlignParams;
use crate::bio::io::{open_sequence_file, LoadedFile};
use crate::bio::motif_scan::MotifAnalysisResult;
use crate::bio::restriction::RestrictionAnalysisResult;
use crate::bio::search::{run_primer_search, SearchProgress, SearchResults};
use crate::bio::structure::{analyze_primer, analyze_primer_pair, extract_primer_at};
use crate::model::codon::{load_embedded_codon_tables, CodonTable};
use crate::model::database::{PrimerDatabaseStore, SynthesisOrderForm};
use crate::model::enzyme::{load_embedded_enzymes, EnzymeFilter, RestrictionEnzyme};
use crate::model::motif::{load_embedded_motifs, BioMotif};
use crate::model::preferences::{Preferences, UiLang};
use crate::model::primer::{
    PrimerAnalysis, PrimerPairAnalysis, PrimerStrand, SecondaryStructureKind,
};
use crate::model::search_params::SearchCriteria;
use crate::model::sequence::{AlignmentData, SeqType, SequenceDocument, StrandView};
use crate::platform::audio::VoiceSpeaker;
use eframe::egui;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WorkspaceTab {
    SequenceManager,
    Primer,
    OligoTools,
    Knockout,
    PointMutation,
    GenomeBrowser,
    TraceAlign,
    Enzyme,
    Motif,
    Align,
    Multiplex,
    Database,
    PlasmidMap,
    Cloning,
    Whiteboard,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PasteMode {
    AsIs,
    Reversed,
    Complemented,
    ReverseComplemented,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GraphKind {
    MeltingTemp,
    GcPercent,
    InternalStability,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnzymeViewTab {
    Table,
    Sequence,
    Map,
    NonCutters,
}

#[derive(Debug, Clone)]
pub struct MultiplexPrimerEntry {
    pub name: String,
    pub strand: PrimerStrand,
    pub seq_no: i32,
    pub sequence: String,
    pub selected: bool,
}

pub struct EditPrimerState {
    pub open: bool,
    pub strand: PrimerStrand,
    pub seq_text: String,
    pub pos_seq_no: i32,
    pub analysis: Option<PrimerAnalysis>,
    pub enzyme_result: Option<RestrictionAnalysisResult>,
    pub orig_enzyme_result: Option<RestrictionAnalysisResult>,
    pub dirty: bool,
}

impl Default for EditPrimerState {
    fn default() -> Self {
        Self {
            open: false,
            strand: PrimerStrand::Sense,
            seq_text: String::new(),
            pos_seq_no: 1,
            analysis: None,
            enzyme_result: None,
            orig_enzyme_result: None,
            dirty: false,
        }
    }
}

pub struct ImportWizardState {
    pub open: bool,
    pub suggested_name: String,
    pub file_path: PathBuf,
    pub raw_lines: Vec<String>,
    pub expected_type: SeqType,
}

pub struct PasteModalState {
    pub open: bool,
    pub raw_text: String,
    pub mode: PasteMode,
    pub target_edit_primer: bool,
}

pub struct PrimerManApp {
    pub prefs: Preferences,
    pub docs: Vec<SequenceDocument>,
    pub active_doc_idx: usize,
    pub next_doc_id: u64,
    pub active_tab: WorkspaceTab,

    // Shared bioinformatics libraries
    pub codon_tables: Vec<CodonTable>,
    pub enzymes: Vec<RestrictionEnzyme>,
    pub enzyme_filter: EnzymeFilter,
    pub motifs: Vec<BioMotif>,

    // Sequence Manager state
    pub show_header: bool,
    pub strand_view: StrandView,
    pub base_grouping: usize,
    pub find_query: String,
    pub find_cursor: usize,
    pub goto_pos_text: String,
    pub start_5p_text: String,
    pub speak_while_typing: bool,
    pub speaker: VoiceSpeaker,
    pub align_cursor_row: usize,
    pub align_cursor_col: usize,
    pub new_seq_buffer: String,
    pub show_new_seq_dialog: bool,
    pub new_seq_type: SeqType,
    pub new_seq_name: String,

    // Core primer design state
    pub direct_select_strand: PrimerStrand,
    pub direct_select_scroll_base: usize,
    pub current_pair: Option<PrimerPairAnalysis>,
    pub selected_structure_btn: (PrimerStrand, SecondaryStructureKind),
    pub show_cross_dimer_in_box: bool,
    pub search_criteria: SearchCriteria,
    pub show_search_criteria: bool,
    pub show_search_params: bool,
    pub show_search_progress: bool,
    pub show_search_results: bool,
    pub search_results_tab: usize,
    pub search_results: SearchResults,
    pub search_progress: Arc<Mutex<SearchProgress>>,
    pub search_cancel: Arc<AtomicBool>,
    pub search_pending_results: Arc<Mutex<Option<SearchResults>>>,
    pub search_sort_col: usize,
    pub search_sort_asc: bool,
    pub edit_primer: EditPrimerState,

    // Multiplex/Nested state
    pub multiplex_pool: Vec<MultiplexPrimerEntry>,
    pub multiplex_zoom_start: f32,
    pub multiplex_zoom_span: f32,
    pub multiplex_new_name: String,
    pub multiplex_new_strand: PrimerStrand,
    pub multiplex_new_seq_no: i32,
    pub multiplex_new_seq: String,

    // Enzyme & Motif state
    pub enzyme_search_query: String,
    pub enzyme_selected_all: Vec<usize>,
    pub enzyme_selected_cur: Vec<usize>,
    pub enzyme_last_all_click: Option<usize>,
    pub enzyme_last_cur_click: Option<usize>,
    pub enzyme_result: Option<RestrictionAnalysisResult>,
    pub enzyme_view_tab: EnzymeViewTab,
    pub enzyme_max_cuts: usize, // 0 = All
    pub show_enzyme_filter: bool,
    pub show_enzyme_editor: bool,
    pub enzyme_edit_idx: Option<usize>,
    pub enzyme_edit_name: String,
    pub enzyme_edit_site: String,
    pub enzyme_edit_heat: bool,

    pub motif_search_query: String,
    pub motif_selected_all: Vec<usize>,
    pub motif_selected_cur: Vec<usize>,
    pub motif_last_all_click: Option<usize>,
    pub motif_last_cur_click: Option<usize>,
    pub motif_result: Option<MotifAnalysisResult>,
    pub motif_view_tab: EnzymeViewTab,
    pub motif_max_sites: usize,
    pub show_motif_editor: bool,
    pub motif_edit_idx: Option<usize>,
    pub motif_edit_name: String,
    pub motif_edit_pattern: String,
    pub motif_edit_desc: String,

    // Align state
    pub align_selected_doc_ids: Vec<u64>,
    pub align_params: AlignParams,
    pub align_running: Arc<AtomicBool>,
    pub align_pending: Arc<Mutex<Option<Result<(AlignmentData, f32, SeqType), String>>>>,
    pub align_last_score: Option<f32>,

    // Database & Order Form state
    pub db_store: PrimerDatabaseStore,
    pub oligo_tools: crate::ui::oligo_ui::OligoToolsState,
    pub ko_state: crate::ui::ko_ui::KoModuleState,
    pub browser_state: crate::ui::browser_ui::GenomeBrowserState,
    pub trace_align: crate::ui::trace_align_ui::TraceAlignState,
    pub whiteboard: crate::ui::whiteboard_ui::WhiteboardState,
    pub plasmid_map: crate::ui::plasmid_ui::PlasmidMapState,
    pub cloning: crate::ui::cloning_ui::CloningState,
    pub db_selected_primer_idx: Option<usize>,
    pub db_new_set_name: String,
    pub db_add_name: String,
    pub db_add_strand: PrimerStrand,
    pub db_add_seq_no: i32,
    pub db_add_seq: String,
    pub db_add_notes: String,
    pub show_db_add_dialog: bool,
    pub db_editing_idx: Option<usize>,
    pub order_form: SynthesisOrderForm,
    pub show_order_form: bool,

    // Reports & Graphs state
    pub show_structure_report: bool,
    pub structure_report_title: String,
    pub structure_report_items: Vec<crate::model::primer::SecondaryStructure>,
    pub show_optical_activity: bool,
    pub show_hyb_time: bool,
    pub hyb_len: usize,
    pub hyb_conc_nm: f64,
    pub show_primer_stability: bool,
    pub primer_stability_strand: PrimerStrand,
    pub show_seq_graph: bool,
    pub seq_graph_kind: GraphKind,

    // Dialogs & Modals
    pub show_preferences: bool,
    pub show_rating_params: bool,
    pub show_degenerate_bases: bool,
    pub show_amino_acids: bool,
    pub show_codon_editor: bool,
    pub codon_editor_table_idx: usize,
    pub codon_editor_move_codon: String,
    pub codon_editor_target_aa: char,
    pub codon_editor_name_buf: String,
    pub show_translate_dialog: bool,
    pub translate_to_protein: bool,
    pub translate_table_idx: usize,
    pub translate_frame: i8,
    pub import_wizard: Option<ImportWizardState>,
    pub paste_modal: Option<PasteModalState>,
    pub show_about: bool,

    // Toast / status notification
    pub status_msg: String,
    pub status_is_error: bool,
}

impl PrimerManApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        crate::ui::configure_fonts(&cc.egui_ctx);
        let prefs = Preferences::load();
        let ko_state = crate::ui::ko_ui::KoModuleState::new(&prefs);
        let mut visuals = if prefs.dark_mode {
            egui::Visuals::dark()
        } else {
            egui::Visuals::light()
        };
        visuals.window_corner_radius = egui::CornerRadius::same(6);
        cc.egui_ctx.set_visuals(visuals);

        let codon_tables = load_embedded_codon_tables();
        let enzymes = load_embedded_enzymes();
        let motifs = load_embedded_motifs();
        let db_store = PrimerDatabaseStore::load();

        let mut app = Self {
            prefs,
            docs: Vec::new(),
            active_doc_idx: 0,
            next_doc_id: 1,
            active_tab: WorkspaceTab::SequenceManager,
            codon_tables,
            enzymes,
            enzyme_filter: EnzymeFilter::default(),
            motifs,
            show_header: true,
            strand_view: StrandView::DsDna,
            base_grouping: 10,
            find_query: String::new(),
            find_cursor: 0,
            goto_pos_text: "1".to_string(),
            start_5p_text: "1".to_string(),
            speak_while_typing: false,
            speaker: VoiceSpeaker::new(),
            align_cursor_row: 0,
            align_cursor_col: 0,
            new_seq_buffer: String::new(),
            show_new_seq_dialog: false,
            new_seq_type: SeqType::Dna,
            new_seq_name: "Untitled".to_string(),
            direct_select_strand: PrimerStrand::Sense,
            direct_select_scroll_base: 0,
            current_pair: None,
            selected_structure_btn: (PrimerStrand::Sense, SecondaryStructureKind::Hairpin),
            show_cross_dimer_in_box: false,
            search_criteria: SearchCriteria::default(),
            show_search_criteria: false,
            show_search_params: false,
            show_search_progress: false,
            show_search_results: false,
            search_results_tab: 0,
            search_results: SearchResults::default(),
            search_progress: Arc::new(Mutex::new(SearchProgress::default())),
            search_cancel: Arc::new(AtomicBool::new(false)),
            search_pending_results: Arc::new(Mutex::new(None)),
            search_sort_col: 1,
            search_sort_asc: false,
            edit_primer: EditPrimerState::default(),
            multiplex_pool: Vec::new(),
            multiplex_zoom_start: 0.0,
            multiplex_zoom_span: 0.25,
            multiplex_new_name: "MP1".to_string(),
            multiplex_new_strand: PrimerStrand::Sense,
            multiplex_new_seq_no: 1,
            multiplex_new_seq: String::new(),
            enzyme_search_query: String::new(),
            enzyme_selected_all: Vec::new(),
            enzyme_selected_cur: Vec::new(),
            enzyme_last_all_click: None,
            enzyme_last_cur_click: None,
            enzyme_result: None,
            enzyme_view_tab: EnzymeViewTab::Table,
            enzyme_max_cuts: 0,
            show_enzyme_filter: false,
            show_enzyme_editor: false,
            enzyme_edit_idx: None,
            enzyme_edit_name: String::new(),
            enzyme_edit_site: "G^AATTC".to_string(),
            enzyme_edit_heat: false,
            motif_search_query: String::new(),
            motif_selected_all: Vec::new(),
            motif_selected_cur: Vec::new(),
            motif_last_all_click: None,
            motif_last_cur_click: None,
            motif_result: None,
            motif_view_tab: EnzymeViewTab::Table,
            motif_max_sites: 0,
            show_motif_editor: false,
            motif_edit_idx: None,
            motif_edit_name: String::new(),
            motif_edit_pattern: "TATAAT".to_string(),
            motif_edit_desc: String::new(),
            align_selected_doc_ids: Vec::new(),
            align_params: AlignParams::default(),
            align_running: Arc::new(AtomicBool::new(false)),
            align_pending: Arc::new(Mutex::new(None)),
            align_last_score: None,
            db_store,
            oligo_tools: crate::ui::oligo_ui::OligoToolsState::default(),
            ko_state,
            browser_state: crate::ui::browser_ui::GenomeBrowserState::default(),
            trace_align: crate::ui::trace_align_ui::TraceAlignState::default(),
            whiteboard: crate::ui::whiteboard_ui::WhiteboardState::default(),
            plasmid_map: crate::ui::plasmid_ui::PlasmidMapState::default(),
            cloning: crate::ui::cloning_ui::CloningState::default(),
            db_selected_primer_idx: None,
            db_new_set_name: String::new(),
            db_add_name: "Primer1".to_string(),
            db_add_strand: PrimerStrand::Sense,
            db_add_seq_no: 1,
            db_add_seq: String::new(),
            db_add_notes: String::new(),
            show_db_add_dialog: false,
            db_editing_idx: None,
            order_form: SynthesisOrderForm::default(),
            show_order_form: false,
            show_structure_report: false,
            structure_report_title: String::new(),
            structure_report_items: Vec::new(),
            show_optical_activity: false,
            show_hyb_time: false,
            hyb_len: 20,
            hyb_conc_nm: 250.0,
            show_primer_stability: false,
            primer_stability_strand: PrimerStrand::Sense,
            show_seq_graph: false,
            seq_graph_kind: GraphKind::MeltingTemp,
            show_preferences: false,
            show_rating_params: false,
            show_degenerate_bases: false,
            show_amino_acids: false,
            show_codon_editor: false,
            codon_editor_table_idx: 0,
            codon_editor_move_codon: String::new(),
            codon_editor_target_aa: 'M',
            codon_editor_name_buf: String::new(),
            show_translate_dialog: false,
            translate_to_protein: true,
            translate_table_idx: 0,
            translate_frame: 1,
            import_wizard: None,
            paste_modal: None,
            show_about: false,
            status_msg: String::new(),
            status_is_error: false,
        };

        // Start with built-in public-domain human TNF-alpha CDS (NCBI RefSeq NM_000594)
        // so users can immediately explore all primer design and analysis tools.
        let sample = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA".to_string();
        let doc = SequenceDocument::new_dna(
            app.alloc_doc_id(),
            "Sample_TNF_CDS".to_string(),
            "Human TNF-alpha coding sequence (NCBI RefSeq NM_000594)".to_string(),
            sample,
        );
        app.push_document(doc);

        app
    }

    pub fn is_zh(&self) -> bool {
        self.prefs.ui_language == UiLang::Chinese
    }

    pub fn alloc_doc_id(&mut self) -> u64 {
        let id = self.next_doc_id;
        self.next_doc_id += 1;
        id
    }

    pub fn set_status(&mut self, msg: impl Into<String>, is_error: bool) {
        self.status_msg = msg.into();
        self.status_is_error = is_error;
    }

    pub fn active_doc(&self) -> Option<&SequenceDocument> {
        self.docs.get(self.active_doc_idx)
    }

    pub fn active_doc_mut(&mut self) -> Option<&mut SequenceDocument> {
        self.docs.get_mut(self.active_doc_idx)
    }

    pub fn push_document(&mut self, doc: SequenceDocument) {
        let seq_len = doc.active_seq().len();
        let start_5p = doc.start_5p;
        self.docs.push(doc);
        self.active_doc_idx = self.docs.len() - 1;
        self.start_5p_text = start_5p.to_string();
        self.sync_search_range_to_active_doc(seq_len, start_5p);
        self.init_default_primer_pair();
    }

    pub fn sync_search_range_to_active_doc(&mut self, seq_len: usize, start_5p: i32) {
        if seq_len == 0 {
            return;
        }
        let end_no = crate::model::iupac::seq_number_at(start_5p, seq_len.saturating_sub(1));
        self.search_criteria.sense_from_seq_no = start_5p;
        self.search_criteria.sense_to_seq_no = end_no;
        self.search_criteria.antisense_from_seq_no = start_5p;
        self.search_criteria.antisense_to_seq_no = end_no;
    }

    pub fn extra_false_priming_templates(&self) -> Vec<(String, String)> {
        let active_id = self.active_doc().map(|d| d.id);
        self.docs
            .iter()
            .filter(|d| {
                Some(d.id) != active_id
                    && self.search_criteria.extra_false_priming_doc_ids.contains(&d.id)
            })
            .filter_map(|d| d.active_dna().map(|s| (d.name.clone(), s)))
            .collect()
    }

    pub fn init_default_primer_pair(&mut self) {
        let Some(doc) = self.active_doc() else {
            self.current_pair = None;
            return;
        };
        let Some(dna) = doc.active_dna() else {
            self.current_pair = None;
            return;
        };
        let len = self.prefs.default_primer_length.clamp(10, 70).min(dna.len());
        if len < 10 || dna.len() < len * 2 {
            self.current_pair = None;
            return;
        }
        let start_5p = doc.start_5p;
        let extras = self.extra_false_priming_templates();
        let (s_seq, s_pos) = extract_primer_at(&dna, 0, len, PrimerStrand::Sense).unwrap();
        let a_target = (dna.len() - 1).min(300.max(len * 2 - 1));
        let (a_seq, a_pos) =
            extract_primer_at(&dna, a_target, len, PrimerStrand::AntiSense).unwrap();
        let sense = analyze_primer(&s_seq, PrimerStrand::Sense, s_pos, &dna, start_5p, &extras, &self.prefs);
        let anti = analyze_primer(&a_seq, PrimerStrand::AntiSense, a_pos, &dna, start_5p, &extras, &self.prefs);
        self.current_pair = Some(analyze_primer_pair(sense, anti, &dna, &self.prefs));
    }

    pub fn select_primer_at(&mut self, pos_0based: usize, strand: PrimerStrand) {
        let Some(doc) = self.active_doc() else { return };
        let Some(dna) = doc.active_dna() else { return };
        let start_5p = doc.start_5p;
        let len = self.prefs.default_primer_length.clamp(10, 70).min(dna.len());
        let Some((seq, real_pos)) = extract_primer_at(&dna, pos_0based, len, strand) else {
            return;
        };
        let extras = self.extra_false_priming_templates();
        let updated = analyze_primer(&seq, strand, real_pos, &dna, start_5p, &extras, &self.prefs);
        let pair = match self.current_pair.take() {
            Some(existing) => match strand {
                PrimerStrand::Sense => analyze_primer_pair(updated, existing.antisense, &dna, &self.prefs),
                PrimerStrand::AntiSense => analyze_primer_pair(existing.sense, updated, &dna, &self.prefs),
            },
            None => {
                let other_strand = match strand {
                    PrimerStrand::Sense => PrimerStrand::AntiSense,
                    PrimerStrand::AntiSense => PrimerStrand::Sense,
                };
                let other_pos = match other_strand {
                    PrimerStrand::Sense => real_pos.saturating_sub(200),
                    PrimerStrand::AntiSense => (real_pos + 200).min(dna.len().saturating_sub(1)),
                };
                let (o_seq, o_pos) = extract_primer_at(&dna, other_pos, len, other_strand).unwrap();
                let other = analyze_primer(&o_seq, other_strand, o_pos, &dna, start_5p, &extras, &self.prefs);
                match strand {
                    PrimerStrand::Sense => analyze_primer_pair(updated, other, &dna, &self.prefs),
                    PrimerStrand::AntiSense => analyze_primer_pair(other, updated, &dna, &self.prefs),
                }
            }
        };
        self.current_pair = Some(pair);
    }

    pub fn reanalyze_current_pair(&mut self) {
        let Some(pair) = self.current_pair.take() else {
            return;
        };
        let Some(doc) = self.active_doc() else { return };
        let Some(dna) = doc.active_dna() else { return };
        let start_5p = doc.start_5p;
        let extras = self.extra_false_priming_templates();
        let s = analyze_primer(
            &pair.sense.sequence,
            PrimerStrand::Sense,
            pair.sense.pos_0based,
            &dna,
            start_5p,
            &extras,
            &self.prefs,
        );
        let a = analyze_primer(
            &pair.antisense.sequence,
            PrimerStrand::AntiSense,
            pair.antisense.pos_0based,
            &dna,
            start_5p,
            &extras,
            &self.prefs,
        );
        self.current_pair = Some(analyze_primer_pair(s, a, &dna, &self.prefs));
    }

    pub fn start_primer_search(&mut self) {
        let Some(doc) = self.active_doc() else {
            self.set_status("No sequence loaded.", true);
            return;
        };
        let Some(dna) = doc.active_dna() else {
            self.set_status("Selected sequence must be DNA for primer design.", true);
            return;
        };
        let start_5p = doc.start_5p;
        let criteria = self.search_criteria.clone();
        let prefs = self.prefs.clone();
        let cur_s = self.current_pair.as_ref().map(|p| p.sense.clone());
        let cur_a = self.current_pair.as_ref().map(|p| p.antisense.clone());
        let extras = self.extra_false_priming_templates();

        self.search_cancel.store(false, std::sync::atomic::Ordering::SeqCst);
        if let Ok(mut p) = self.search_progress.lock() {
            *p = SearchProgress {
                running: true,
                status: "Starting search...".to_string(),
                ..Default::default()
            };
        }
        if let Ok(mut slot) = self.search_pending_results.lock() {
            *slot = None;
        }
        self.show_search_criteria = false;
        self.show_search_params = false;
        self.show_search_progress = true;

        let cancel = self.search_cancel.clone();
        let prog = self.search_progress.clone();
        let out_slot = self.search_pending_results.clone();

        std::thread::spawn(move || {
            let res = run_primer_search(
                &dna,
                start_5p,
                &criteria,
                &prefs,
                cur_s.as_ref(),
                cur_a.as_ref(),
                &extras,
                &cancel,
                &prog,
            );
            if let Ok(mut slot) = out_slot.lock() {
                *slot = Some(res);
            }
        });
    }

    pub fn open_file_dialog(&mut self, expected_type: SeqType) {
        if let Some(path) = rfd::FileDialog::new()
            .add_filter(
                "Sequences, Plasmids & Alignments",
                &["fasta", "fa", "fas", "seq", "pro", "gb", "gbk", "dna", "pmdna", "aln", "pmseq", "txt"],
            )
            .add_filter("All Files", &["*"])
            .pick_file()
        {
            self.load_path(&path, expected_type);
        }
    }

    pub fn load_path(&mut self, path: &std::path::Path, expected_type: SeqType) {
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        if matches!(ext.as_str(), "gb" | "gbk" | "gbff" | "genbank" | "dna" | "pmdna") {
            if let Ok(pdoc) = crate::bio::plasmid_io::load_plasmid_from_file(path) {
                self.plasmid_map.load_plasmid(pdoc);
            }
        }
        let id = self.alloc_doc_id();
        match open_sequence_file(path, id, expected_type) {
            Ok(LoadedFile::Document(doc)) => {
                let name = doc.name.clone();
                self.prefs.add_recent_file(&path.to_string_lossy());
                let _ = self.prefs.save();
                self.push_document(doc);
                self.enzyme_result = None;
                self.motif_result = None;
                self.set_status(format!("Opened {}", name), false);
            }
            Ok(LoadedFile::NeedsImportWizard {
                suggested_name,
                file_path,
                raw_lines,
                expected_type,
            }) => {
                self.import_wizard = Some(ImportWizardState {
                    open: true,
                    suggested_name,
                    file_path,
                    raw_lines,
                    expected_type,
                });
            }
            Err(e) => self.set_status(e, true),
        }
    }

    pub fn save_active_dialog(&mut self, save_as: bool) {
        let Some(doc) = self.active_doc().cloned() else {
            return;
        };
        let target = if !save_as {
            doc.file_path.clone()
        } else {
            None
        };
        let path = target.or_else(|| {
            rfd::FileDialog::new()
                .set_file_name(format!("{}.pmseq", doc.name))
                .add_filter("primerMAN Sequence (*.pmseq)", &["pmseq"])
                .add_filter("FASTA (*.fasta)", &["fasta", "fa"])
                .save_file()
        });
        if let Some(p) = path {
            match crate::bio::io::save_document(&doc, &p) {
                Ok(()) => {
                    if let Some(d) = self.active_doc_mut() {
                        d.file_path = Some(p.clone());
                        d.dirty = false;
                    }
                    self.prefs.add_recent_file(&p.to_string_lossy());
                    let _ = self.prefs.save();
                    self.set_status(format!("Saved {}", p.display()), false);
                }
                Err(e) => self.set_status(e, true),
            }
        }
    }

    pub fn sync_multiplex_from_search(&mut self) {
        let mut added = 0usize;
        for sp in self.search_results.sense_primers.iter().take(25) {
            if !self.multiplex_pool.iter().any(|e| e.sequence == sp.sequence) {
                self.multiplex_pool.push(MultiplexPrimerEntry {
                    name: format!("S{}", sp.seq_no),
                    strand: PrimerStrand::Sense,
                    seq_no: sp.seq_no,
                    sequence: sp.sequence.clone(),
                    selected: false,
                });
                added += 1;
            }
        }
        for ap in self.search_results.antisense_primers.iter().take(25) {
            if !self.multiplex_pool.iter().any(|e| e.sequence == ap.sequence) {
                self.multiplex_pool.push(MultiplexPrimerEntry {
                    name: format!("AS{}", ap.seq_no),
                    strand: PrimerStrand::AntiSense,
                    seq_no: ap.seq_no,
                    sequence: ap.sequence.clone(),
                    selected: false,
                });
                added += 1;
            }
        }
        if added == 0 {
            if let Some(pair) = &self.current_pair {
                if !self.multiplex_pool.iter().any(|e| e.sequence == pair.sense.sequence) {
                    self.multiplex_pool.push(MultiplexPrimerEntry {
                        name: format!("S{}", pair.sense.seq_no),
                        strand: PrimerStrand::Sense,
                        seq_no: pair.sense.seq_no,
                        sequence: pair.sense.sequence.clone(),
                        selected: true,
                    });
                }
                if !self.multiplex_pool.iter().any(|e| e.sequence == pair.antisense.sequence) {
                    self.multiplex_pool.push(MultiplexPrimerEntry {
                        name: format!("AS{}", pair.antisense.seq_no),
                        strand: PrimerStrand::AntiSense,
                        seq_no: pair.antisense.seq_no,
                        sequence: pair.antisense.sequence.clone(),
                        selected: true,
                    });
                }
            }
        }
    }

    pub fn poll_background_jobs(&mut self, ctx: &egui::Context) {
        let mut search_done = false;
        if let Ok(mut slot) = self.search_pending_results.lock() {
            if let Some(res) = slot.take() {
                self.search_results = res;
                search_done = true;
            }
        }
        if search_done {
            if !self.search_results.pairs.is_empty() {
                self.current_pair = Some(self.search_results.pairs[0].clone());
                self.search_results_tab = 0;
            } else if !self.search_results.sense_primers.is_empty() {
                self.search_results_tab = 1;
            } else if !self.search_results.antisense_primers.is_empty() {
                self.search_results_tab = 2;
            }
            self.set_status(
                format!(
                    "Search finished: {} pairs, {} sense, {} anti-sense",
                    self.search_results.pairs.len(),
                    self.search_results.sense_primers.len(),
                    self.search_results.antisense_primers.len()
                ),
                false,
            );
            ctx.request_repaint();
        }

        let align_res = self
            .align_pending
            .lock()
            .ok()
            .and_then(|mut s| s.take());
        if let Some(res) = align_res {
            self.align_running.store(false, std::sync::atomic::Ordering::SeqCst);
            match res {
                Ok((aln, score, st)) => {
                    self.align_last_score = Some(score);
                    let id = self.alloc_doc_id();
                    let mut doc = SequenceDocument::new_alignment(
                        id,
                        format!("Aligned_{}", id),
                        aln,
                    );
                    doc.seq_type = st;
                    self.push_document(doc);
                    self.active_tab = WorkspaceTab::SequenceManager;
                    self.set_status(format!("Multiple alignment complete (score {:.1})", score), false);
                }
                Err(e) => self.set_status(e, true),
            }
            ctx.request_repaint();
        }

        let searching = self.search_progress.lock().map(|p| p.running).unwrap_or(false);
        if searching || self.align_running.load(std::sync::atomic::Ordering::Relaxed) {
            ctx.request_repaint_after(std::time::Duration::from_millis(80));
        }
    }

    pub fn handle_shortcuts(&mut self, ctx: &egui::Context) {
        let ctrl = ctx.input(|i| i.modifiers.ctrl || i.modifiers.mac_cmd);
        if !ctrl {
            return;
        }
        ctx.input(|i| {
            if i.key_pressed(egui::Key::O) {
                self.open_file_dialog(SeqType::Dna);
            } else if i.key_pressed(egui::Key::S) {
                if self.active_tab == WorkspaceTab::Whiteboard {
                    if let Some(res) = self.whiteboard.save_md_dialog(false) {
                        match res {
                            Ok(msg) => self.set_status(msg, false),
                            Err(e) => self.set_status(e, true),
                        }
                    }
                } else {
                    self.save_active_dialog(false);
                }
            } else if i.key_pressed(egui::Key::R) {
                self.show_preferences = true;
            } else if i.key_pressed(egui::Key::B) {
                self.show_degenerate_bases = true;
            } else if i.key_pressed(egui::Key::H) {
                self.show_header = !self.show_header;
            } else if i.key_pressed(egui::Key::G) {
                self.active_tab = WorkspaceTab::SequenceManager;
            } else if i.key_pressed(egui::Key::P) {
                self.active_tab = WorkspaceTab::Primer;
            } else if i.key_pressed(egui::Key::E) {
                self.active_tab = WorkspaceTab::Enzyme;
            } else if i.key_pressed(egui::Key::M) {
                self.active_tab = WorkspaceTab::Motif;
            } else if i.key_pressed(egui::Key::W) {
                self.active_tab = WorkspaceTab::Whiteboard;
            } else if i.key_pressed(egui::Key::Num3) {
                self.base_grouping = 3;
            } else if i.key_pressed(egui::Key::Num0) {
                self.base_grouping = 10;
            }
        });
    }
}

impl eframe::App for PrimerManApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.poll_background_jobs(ctx);
        self.ko_state.process_events();
        if let Some(md) = self.ko_state.pending_auto_md.take() {
            self.whiteboard.open_interactive_md_doc(md, false);
            self.set_status("已自动同步最新交互式引物图谱至白板 Markdown (.md)", false);
        }
        self.browser_state.poll_events();
        self.handle_shortcuts(ctx);

        self.draw_top_bar(ctx);
        self.draw_status_bar(ctx);

        egui::CentralPanel::default().show(ctx, |ui| match self.active_tab {
            WorkspaceTab::SequenceManager => crate::ui::seq_manager::draw(self, ui),
            WorkspaceTab::Primer => crate::ui::primer_main::draw(self, ui),
            WorkspaceTab::OligoTools => crate::ui::oligo_ui::draw(self, ui),
            WorkspaceTab::Knockout => crate::ui::ko_ui::draw_knockout_tab(self, ctx, ui),
            WorkspaceTab::PointMutation => crate::ui::ko_ui::draw_mutation_tab(self, ctx, ui),
            WorkspaceTab::GenomeBrowser => crate::ui::browser_ui::draw(self, ctx, ui),
            WorkspaceTab::TraceAlign => crate::ui::trace_align_ui::draw(self, ctx, ui),
            WorkspaceTab::Enzyme => crate::ui::enzyme_ui::draw(self, ui),
            WorkspaceTab::Motif => crate::ui::motif_ui::draw(self, ui),
            WorkspaceTab::Align => crate::ui::align_ui::draw(self, ui),
            WorkspaceTab::Multiplex => crate::ui::multiplex::draw(self, ui),
            WorkspaceTab::Database => crate::ui::database_ui::draw(self, ui),
            WorkspaceTab::PlasmidMap => crate::ui::plasmid_ui::draw(self, ctx, ui),
            WorkspaceTab::Cloning => crate::ui::cloning_ui::draw(self, ctx, ui),
            WorkspaceTab::Whiteboard => crate::ui::whiteboard_ui::draw(self, ctx, ui),
        });

        // Floating dialogs & secondary windows
        crate::ui::primer_search::draw_dialogs(self, ctx);
        crate::ui::primer_edit::draw_window(self, ctx);
        crate::ui::reports::draw_windows(self, ctx);
        crate::ui::graphs::draw_windows(self, ctx);
        crate::ui::database_ui::draw_dialogs(self, ctx);
        crate::ui::enzyme_ui::draw_dialogs(self, ctx);
        crate::ui::motif_ui::draw_dialogs(self, ctx);
        crate::ui::dialogs::draw_all(self, ctx);
        crate::ui::ko_ui::draw_overlays(self, ctx);
        crate::ui::browser_ui::draw_modals(self, ctx);
    }
}

impl PrimerManApp {
    pub fn open_save_single_primer_dialog(
        &mut self,
        default_name: impl Into<String>,
        strand: PrimerStrand,
        seq_no: i32,
        seq: impl Into<String>,
        notes: impl Into<String>,
    ) {
        self.db_editing_idx = None;
        self.db_add_name = default_name.into();
        self.db_add_strand = strand;
        self.db_add_seq_no = seq_no;
        self.db_add_seq = crate::model::iupac::sanitize_dna(&seq.into());
        self.db_add_notes = notes.into();
        self.show_db_add_dialog = true;
    }

    fn draw_top_bar(&mut self, ctx: &egui::Context) {
        let zh = self.is_zh();
        egui::TopBottomPanel::top("menu_bar").show(ctx, |ui| {
            egui::menu::bar(ui, |ui| {
                ui.menu_button(crate::ui::tr(zh, "File", "文件"), |ui| {
                    if ui.button(crate::ui::tr(zh, "New DNA Sequence...", "新建 DNA 序列...")).clicked() {
                        self.new_seq_type = SeqType::Dna;
                        self.new_seq_name = format!("Seq{}", self.next_doc_id);
                        self.new_seq_buffer.clear();
                        self.show_new_seq_dialog = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "New Protein Sequence...", "新建蛋白序列...")).clicked() {
                        self.new_seq_type = SeqType::Protein;
                        self.new_seq_name = format!("Prot{}", self.next_doc_id);
                        self.new_seq_buffer.clear();
                        self.show_new_seq_dialog = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(crate::ui::tr(zh, "Open DNA / Alignment... (Ctrl+O)", "打开 DNA/比对... (Ctrl+O)")).clicked() {
                        self.open_file_dialog(SeqType::Dna);
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Open Protein Sequence...", "打开蛋白序列...")).clicked() {
                        self.open_file_dialog(SeqType::Protein);
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Save (Ctrl+S)", "保存 (Ctrl+S)")).clicked() {
                        self.save_active_dialog(false);
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Save As...", "另存为...")).clicked() {
                        self.save_active_dialog(true);
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(crate::ui::tr(zh, "Open Plasmid Map (.gb / .dna)...", "打开质粒图谱 (.gb / .dna)...")).clicked() {
                        if let Some(path) = rfd::FileDialog::new()
                            .add_filter("Plasmid Files (*.gb, *.gbk, *.dna, *.pmdna)", &["gb", "gbk", "gbff", "dna", "pmdna", "fasta", "fa"])
                            .add_filter("All Files", &["*"])
                            .pick_file()
                        {
                            match crate::bio::plasmid_io::load_plasmid_from_file(&path) {
                                Ok(pdoc) => {
                                    let msg = format!(
                                        "{}: {} ({} bp)",
                                        crate::ui::tr(zh, "Opened plasmid", "已打开质粒"),
                                        pdoc.name,
                                        pdoc.len()
                                    );
                                    self.plasmid_map.load_plasmid(pdoc);
                                    self.active_tab = WorkspaceTab::PlasmidMap;
                                    self.set_status(msg, false);
                                }
                                Err(e) => self.set_status(e, true),
                            }
                        }
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Open Markdown Whiteboard (.md)...", "打开 Markdown 白板 (.md)...")).clicked() {
                        if let Some(res) = self.whiteboard.open_md_dialog() {
                            match res {
                                Ok(msg) => {
                                    self.active_tab = WorkspaceTab::Whiteboard;
                                    self.set_status(msg, false);
                                }
                                Err(e) => self.set_status(e, true),
                            }
                        }
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Save Markdown Whiteboard (.md)...", "保存 Markdown 白板 (.md)...")).clicked() {
                        if let Some(res) = self.whiteboard.save_md_dialog(false) {
                            match res {
                                Ok(msg) => self.set_status(msg, false),
                                Err(e) => self.set_status(e, true),
                            }
                        }
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(crate::ui::tr(zh, "Preferences... (Ctrl+R)", "首选项... (Ctrl+R)")).clicked() {
                        self.show_preferences = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Degenerate Bases (Ctrl+B)", "简并碱基表 (Ctrl+B)")).clicked() {
                        self.show_degenerate_bases = true;
                        ui.close_menu();
                    }
                    if !self.prefs.recent_files.is_empty() {
                        ui.separator();
                        let recents = self.prefs.recent_files.clone();
                        for r in recents {
                            if ui.button(&r).clicked() {
                                self.load_path(&PathBuf::from(r), SeqType::Dna);
                                ui.close_menu();
                            }
                        }
                    }
                });

                ui.menu_button(crate::ui::tr(zh, "View", "视图"), |ui| {
                    ui.checkbox(&mut self.show_header, crate::ui::tr(zh, "Show Header (Ctrl+H)", "显示头部信息 (Ctrl+H)"));
                    ui.separator();
                    ui.radio_value(&mut self.strand_view, StrandView::Sense, crate::ui::tr(zh, "Sense Strand", "正义链 (5'→3')"));
                    ui.radio_value(&mut self.strand_view, StrandView::AntiSense, crate::ui::tr(zh, "Anti-sense Strand", "反义链"));
                    ui.radio_value(&mut self.strand_view, StrandView::DsDna, "dsDNA");
                    ui.separator();
                    ui.radio_value(&mut self.base_grouping, 3, crate::ui::tr(zh, "Group by 3 (Ctrl+3)", "3 碱基分组 (Ctrl+3)"));
                    ui.radio_value(&mut self.base_grouping, 10, crate::ui::tr(zh, "Group by 10 (Ctrl+0)", "10 碱基分组 (Ctrl+0)"));
                });

                ui.menu_button(crate::ui::tr(zh, "Function", "功能"), |ui| {
                    if ui.button("Sequence Manager (Ctrl+G)").clicked() {
                        self.active_tab = WorkspaceTab::SequenceManager;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Primer Design (Ctrl+P)", "引物设计 (Ctrl+P)")).clicked() {
                        self.active_tab = WorkspaceTab::Primer;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Primer", "引物")).clicked() {
                        self.active_tab = WorkspaceTab::OligoTools;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Search Primers...", "自动/手动搜索引物...")).clicked() {
                        self.active_tab = WorkspaceTab::Primer;
                        self.show_search_criteria = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Edit Primer / Mutagenesis...", "编辑引物/定点突变...")).clicked() {
                        crate::ui::primer_edit::open_for_current(self, self.direct_select_strand);
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Multiplex / Nested Primers", "多重/巢式引物")).clicked() {
                        self.sync_multiplex_from_search();
                        self.active_tab = WorkspaceTab::Multiplex;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Primer Database", "引物数据库")).clicked() {
                        self.active_tab = WorkspaceTab::Database;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Plasmid Map (Circular / Linear)", "质粒图谱 (环状/线性)")).clicked() {
                        self.active_tab = WorkspaceTab::PlasmidMap;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Molecular Cloning (GG/Gibson/Gateway/Gel)", "分子克隆 (Golden Gate/Gibson/Gateway/电泳)")).clicked() {
                        self.active_tab = WorkspaceTab::Cloning;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Markdown Whiteboard (Ctrl+W)", "Markdown 白板 (Ctrl+W)")).clicked() {
                        self.active_tab = WorkspaceTab::Whiteboard;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(crate::ui::tr(zh, "Restriction Enzymes (Ctrl+E)", "限制性内切酶 (Ctrl+E)")).clicked() {
                        self.active_tab = WorkspaceTab::Enzyme;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Motifs (Ctrl+M)", "模体分析 (Ctrl+M)")).clicked() {
                        self.active_tab = WorkspaceTab::Motif;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Align Cross Species", "跨物种多序列比对")).clicked() {
                        self.active_tab = WorkspaceTab::Align;
                        ui.close_menu();
                    }
                });

                ui.menu_button(crate::ui::tr(zh, "Translate", "翻译"), |ui| {
                    if ui.button(crate::ui::tr(zh, "To Protein...", "翻译为蛋白...")).clicked() {
                        self.translate_to_protein = true;
                        self.show_translate_dialog = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "To DNA (Back-translate)...", "反向翻译为 DNA...")).clicked() {
                        self.translate_to_protein = false;
                        self.show_translate_dialog = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Edit Codon Table...", "编辑密码子表...")).clicked() {
                        self.show_codon_editor = true;
                        self.codon_editor_name_buf = self
                            .codon_tables
                            .get(self.codon_editor_table_idx)
                            .map(|t| t.name.clone())
                            .unwrap_or_default();
                        ui.close_menu();
                    }
                });

                ui.menu_button(crate::ui::tr(zh, "Report", "报告"), |ui| {
                    if ui.button(crate::ui::tr(zh, "Optical Activity & MW", "光活性与分子量")).clicked() {
                        self.show_optical_activity = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Hybridization Time", "杂交时间计算")).clicked() {
                        self.show_hyb_time = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Internal Stability (Primer)", "引物内部稳定性")).clicked() {
                        self.show_primer_stability = true;
                        ui.close_menu();
                    }
                    if let Some(pair) = self.current_pair.clone() {
                        ui.separator();
                        if ui.button(crate::ui::tr(zh, "Sense Hairpin Report", "正义引物发夹报告")).clicked() {
                            self.open_structure_report("Sense Hairpins", pair.sense.hairpins);
                            ui.close_menu();
                        }
                        if ui.button(crate::ui::tr(zh, "Sense Dimer Report", "正义引物二聚体报告")).clicked() {
                            self.open_structure_report("Sense Dimers", pair.sense.dimers);
                            ui.close_menu();
                        }
                        if ui.button(crate::ui::tr(zh, "Cross Dimer Report", "交叉二聚体报告")).clicked() {
                            self.open_structure_report("Cross Dimers", pair.cross_dimers);
                            ui.close_menu();
                        }
                        if ui.button(crate::ui::tr(zh, "Sense False Priming", "正义错误引发报告")).clicked() {
                            self.open_structure_report("Sense False Priming", pair.sense.false_primings);
                            ui.close_menu();
                        }
                    }
                });

                ui.menu_button(crate::ui::tr(zh, "Graph", "曲线图"), |ui| {
                    if ui.button(crate::ui::tr(zh, "Melting Temp (Tm)", "解链温度曲线 (Tm)")).clicked() {
                        self.seq_graph_kind = GraphKind::MeltingTemp;
                        self.show_seq_graph = true;
                        ui.close_menu();
                    }
                    if ui.button("GC%").clicked() {
                        self.seq_graph_kind = GraphKind::GcPercent;
                        self.show_seq_graph = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Internal Stability (5-mer ΔG)", "内部稳定性 (5-mer ΔG)")).clicked() {
                        self.seq_graph_kind = GraphKind::InternalStability;
                        self.show_seq_graph = true;
                        ui.close_menu();
                    }
                });

                ui.menu_button(crate::ui::tr(zh, "Window", "窗口"), |ui| {
                    let count = self.docs.len();
                    for i in 0..count {
                        let title = format!(
                            "{} ({})",
                            self.docs[i].name,
                            self.docs[i].active_seq().len()
                        );
                        if ui.selectable_label(i == self.active_doc_idx, title).clicked() {
                            self.active_doc_idx = i;
                            self.start_5p_text = self.docs[i].start_5p.to_string();
                            self.enzyme_result = None;
                            self.motif_result = None;
                            self.init_default_primer_pair();
                            ui.close_menu();
                        }
                    }
                });

                ui.menu_button(crate::ui::tr(zh, "Help", "帮助"), |ui| {
                    if ui.button(crate::ui::tr(zh, "Degenerate Codes (IUPAC)", "简并碱基表 (IUPAC)")).clicked() {
                        self.show_degenerate_bases = true;
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Amino Acid Symbols (Standard)", "氨基酸符号表 (标准)")).clicked() {
                        self.show_amino_acids = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(crate::ui::tr(zh, "GitHub Repository (zardda/primerMAN)", "GitHub 代码仓库 (zardda/primerMAN)")).clicked() {
                        ui.ctx().open_url(egui::OpenUrl::new_tab("https://github.com/zardda/primerMAN"));
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Releases & Downloads", "版本发布与安装包下载")).clicked() {
                        ui.ctx().open_url(egui::OpenUrl::new_tab("https://github.com/zardda/primerMAN/releases"));
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Report Issue / Feedback", "问题反馈 (GitHub Issues)")).clicked() {
                        ui.ctx().open_url(egui::OpenUrl::new_tab("https://github.com/zardda/primerMAN/issues"));
                        ui.close_menu();
                    }
                    if ui.button(crate::ui::tr(zh, "Built-in PH-1 Genome Source (fg)", "内置禾谷镰孢基因组来源 (fg)")).clicked() {
                        ui.ctx().open_url(egui::OpenUrl::new_tab("http://www.wheatscab.com/"));
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(crate::ui::tr(zh, "About primerMAN", "关于 primerMAN")).clicked() {
                        self.show_about = true;
                        ui.close_menu();
                    }
                });

                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let theme_lbl = if self.prefs.dark_mode { "☀" } else { "🌙" };
                    if ui.button(theme_lbl).on_hover_text("Toggle Dark / Light theme").clicked() {
                        self.prefs.dark_mode = !self.prefs.dark_mode;
                        let visuals = if self.prefs.dark_mode {
                            egui::Visuals::dark()
                        } else {
                            egui::Visuals::light()
                        };
                        ctx.set_visuals(visuals);
                        let _ = self.prefs.save();
                    }
                    let lang_lbl = if zh { "EN" } else { "中文" };
                    if ui.button(lang_lbl).clicked() {
                        self.prefs.ui_language = if zh { UiLang::English } else { UiLang::Chinese };
                        let _ = self.prefs.save();
                    }
                });
            });

            ui.separator();
            // Quick workspace mode ribbon + document switcher
            ui.horizontal_wrapped(|ui| {
                let tabs = [
                    (WorkspaceTab::SequenceManager, crate::ui::tr(zh, "🧬 Sequence Manager", "🧬 序列管理")),
                    (WorkspaceTab::Primer, crate::ui::tr(zh, "🎯 Primer Design", "🎯 引物设计")),
                    (WorkspaceTab::OligoTools, crate::ui::tr(zh, "🧪 Primer", "🧪 引物")),
                    (WorkspaceTab::Knockout, crate::ui::tr(zh, "🧬 Knockout (1F-8R)", "🧬 敲除引物")),
                    (WorkspaceTab::PointMutation, crate::ui::tr(zh, "🔬 Point Mutation", "🔬 点突变引物")),
                    (WorkspaceTab::GenomeBrowser, crate::ui::tr(zh, "🧭 Genome Browser", "🧭 基因组浏览")),
                    (WorkspaceTab::TraceAlign, crate::ui::tr(zh, "📈 Trace Align", "📈 峰图比对")),
                    (WorkspaceTab::Enzyme, crate::ui::tr(zh, "✂ Enzyme", "✂ 酶切分析")),
                    (WorkspaceTab::Motif, crate::ui::tr(zh, "🔎 Motif", "🔎 模体分析")),
                    (WorkspaceTab::Align, crate::ui::tr(zh, "⇄ Align", "⇄ 多序列比对")),
                    (WorkspaceTab::Multiplex, crate::ui::tr(zh, "⋈ Multiplex", "⋈ 多重/巢式")),
                    (WorkspaceTab::Database, crate::ui::tr(zh, "🗄 Database", "🗄 引物数据库")),
                    (WorkspaceTab::PlasmidMap, crate::ui::tr(zh, "🗺 Plasmid Map", "🗺 质粒图谱")),
                    (WorkspaceTab::Cloning, crate::ui::tr(zh, "🧬 Cloning", "🧬 分子克隆")),
                    (WorkspaceTab::Whiteboard, crate::ui::tr(zh, "🗒 Whiteboard (.md)", "🗒 白板 (.md)")),
                ];
                for (tab, label) in tabs {
                    let sel = self.active_tab == tab;
                    if ui.selectable_label(sel, egui::RichText::new(label).strong()).clicked() {
                        if tab == WorkspaceTab::Multiplex {
                            self.sync_multiplex_from_search();
                        }
                        self.active_tab = tab;
                    }
                }
                ui.separator();
                if self.docs.len() > 1 {
                    let names: Vec<String> = self.docs.iter().map(|d| d.name.clone()).collect();
                    egui::ComboBox::from_id_salt("doc_switch_combo")
                        .selected_text(names.get(self.active_doc_idx).cloned().unwrap_or_default())
                        .show_ui(ui, |ui| {
                            for (i, n) in names.iter().enumerate() {
                                if ui.selectable_value(&mut self.active_doc_idx, i, n).clicked() {
                                    self.start_5p_text = self.docs[i].start_5p.to_string();
                                    self.enzyme_result = None;
                                    self.motif_result = None;
                                    self.init_default_primer_pair();
                                }
                            }
                        });
                }
            });
        });
    }

    fn draw_status_bar(&self, ctx: &egui::Context) {
        let zh = self.is_zh();
        egui::TopBottomPanel::bottom("status_bar").show(ctx, |ui| {
            ui.horizontal(|ui| {
                if self.active_tab == WorkspaceTab::PlasmidMap {
                    let topo = match self.plasmid_map.doc.topology {
                        crate::model::plasmid::Topology::Circular => {
                            crate::ui::tr(zh, "Circular", "环状")
                        }
                        crate::model::plasmid::Topology::Linear => {
                            crate::ui::tr(zh, "Linear", "线性")
                        }
                    };
                    ui.label(format!(
                        "{} [{}] {} bp | {} {}",
                        self.plasmid_map.doc.name,
                        topo,
                        self.plasmid_map.doc.len(),
                        self.plasmid_map.doc.features.len(),
                        crate::ui::tr(zh, "features", "个特征")
                    ));
                    ui.separator();
                } else if self.active_tab == WorkspaceTab::Cloning {
                    ui.label(crate::ui::tr(
                        zh,
                        "Molecular Cloning Suite (Digest Gel / Ligation / Golden Gate / Gibson / Gateway)",
                        "分子克隆全流程 (酶切电泳 / 连接 / Golden Gate / Gibson / Gateway)",
                    ));
                    ui.separator();
                } else if self.active_tab == WorkspaceTab::Whiteboard {
                    let dirty_mark = if self.whiteboard.doc.dirty { "*" } else { "" };
                    ui.label(format!(
                        "{}{} ({} {} / {} {} / {:.0}%)",
                        self.whiteboard.doc.title,
                        dirty_mark,
                        self.whiteboard.doc.cards.len(),
                        crate::ui::tr(zh, "cards", "张卡片"),
                        self.whiteboard.doc.edges.len(),
                        crate::ui::tr(zh, "links", "条连线"),
                        self.whiteboard.doc.zoom * 100.0
                    ));
                    ui.separator();
                } else if let Some(doc) = self.active_doc() {
                    let kind = if doc.is_alignment() {
                        "Alignment"
                    } else if doc.active_seq_type() == SeqType::Dna {
                        "DNA"
                    } else {
                        "Protein"
                    };
                    ui.label(format!(
                        "{} [{}] {} bp/aa",
                        doc.name,
                        kind,
                        doc.active_seq().len()
                    ));
                    ui.separator();
                }
                ui.label(format!(
                    "[Na+] eq: {:.1} mM",
                    self.prefs.total_na_eq_mm()
                ));
                if let Some(pair) = &self.current_pair {
                    ui.separator();
                    ui.label(format!(
                        "{}: {:.1} | {}: {} bp | Ta Opt: {:.1} °C",
                        crate::ui::tr(zh, "Rating", "评分"),
                        pair.pair_rating,
                        crate::ui::tr(zh, "Product", "产物"),
                        pair.product_length,
                        pair.ta_opt
                    ));
                }
                if !self.status_msg.is_empty() {
                    ui.separator();
                    let col = if self.status_is_error {
                        egui::Color32::from_rgb(210, 50, 45)
                    } else {
                        egui::Color32::from_rgb(45, 130, 70)
                    };
                    ui.colored_label(col, &self.status_msg);
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.hyperlink_to(
                        egui::RichText::new(crate::ui::tr(
                            zh,
                            "Cite: github.com/zardda/primerMAN",
                            "使用请引用: github.com/zardda/primerMAN",
                        ))
                        .small(),
                        "https://github.com/zardda/primerMAN",
                    )
                    .on_hover_text(crate::ui::tr(
                        zh,
                        "If you use primerMAN in your research or publications, please cite https://github.com/zardda/primerMAN",
                        "如您在科研或论文中使用了本软件，请引用本仓库：https://github.com/zardda/primerMAN",
                    ));
                });
            });
        });
    }

    pub fn open_structure_report(
        &mut self,
        title: impl Into<String>,
        items: Vec<crate::model::primer::SecondaryStructure>,
    ) {
        self.structure_report_title = title.into();
        self.structure_report_items = items;
        self.show_structure_report = true;
    }
}
