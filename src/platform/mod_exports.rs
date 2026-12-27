use crate::bio::motif_scan::MotifAnalysisResult;
use crate::bio::restriction::RestrictionAnalysisResult;
use crate::bio::search::SearchResults;
use crate::model::database::SynthesisOrderForm;
use crate::model::primer::{PrimerAnalysis, PrimerPairAnalysis};
use crate::model::sequence::SequenceDocument;
use chrono::Local;
use std::path::Path;

pub fn export_search_results_csv(results: &SearchResults, path: &Path) -> Result<(), String> {
    let mut wtr = csv::Writer::from_path(path).map_err(|e| e.to_string())?;
    if !results.pairs.is_empty() {
        wtr.write_record([
            "Rank",
            "Pair Rating",
            "Product Size (bp)",
            "Product Tm (C)",
            "Ta Opt (C)",
            "Cross Dimer dG",
            "Sense Pos",
            "Sense Len",
            "Sense Tm (C)",
            "Sense GC%",
            "Sense Seq (5'->3')",
            "AntiSense Pos",
            "AntiSense Len",
            "AntiSense Tm (C)",
            "AntiSense GC%",
            "AntiSense Seq (5'->3')",
        ])
        .map_err(|e| e.to_string())?;
        for (idx, p) in results.pairs.iter().enumerate() {
            wtr.write_record([
                (idx + 1).to_string(),
                format!("{:.1}", p.pair_rating),
                p.product_length.to_string(),
                format!("{:.1}", p.product_tm),
                format!("{:.1}", p.ta_opt),
                format!("{:.2}", p.worst_cross_dimer_dg()),
                p.sense.seq_no.to_string(),
                p.sense.length.to_string(),
                format!("{:.1}", p.sense.tm),
                format!("{:.1}", p.sense.gc_percent),
                p.sense.sequence.clone(),
                p.antisense.seq_no.to_string(),
                p.antisense.length.to_string(),
                format!("{:.1}", p.antisense.tm),
                format!("{:.1}", p.antisense.gc_percent),
                p.antisense.sequence.clone(),
            ])
            .map_err(|e| e.to_string())?;
        }
    } else {
        wtr.write_record(["Strand", "Rating", "Pos", "Length", "Tm (C)", "GC%", "Degeneracy", "Sequence (5'->3')"])
            .map_err(|e| e.to_string())?;
        for s in results.sense_primers.iter().chain(results.antisense_primers.iter()) {
            wtr.write_record([
                s.strand.label().to_string(),
                format!("{:.1}", s.rating),
                s.seq_no.to_string(),
                s.length.to_string(),
                format!("{:.1}", s.tm),
                format!("{:.1}", s.gc_percent),
                s.degeneracy.to_string(),
                s.sequence.clone(),
            ])
            .map_err(|e| e.to_string())?;
        }
    }
    wtr.flush().map_err(|e| e.to_string())
}

pub fn export_restriction_csv(res: &RestrictionAnalysisResult, path: &Path) -> Result<(), String> {
    let mut wtr = csv::Writer::from_path(path).map_err(|e| e.to_string())?;
    wtr.write_record(["Enzyme", "Site", "Overhang", "Cut Count", "Positions (5' Seq No)", "Truncated@50"])
        .map_err(|e| e.to_string())?;
    for hit in &res.hits {
        let pos_list: Vec<String> = hit
            .sites
            .iter()
            .map(|s| format!("{}{}", s.cut_pos_seq_no, if s.strand_sense { "+" } else { "-" }))
            .collect();
        wtr.write_record([
            hit.enzyme.name.clone(),
            hit.enzyme.site_raw.clone(),
            format!("{} {}", hit.enzyme.overhang_type.label(), hit.enzyme.overhang_seq),
            hit.sites.len().to_string(),
            pos_list.join("; "),
            if hit.truncated_at_50 { "Yes" } else { "No" }.to_string(),
        ])
        .map_err(|e| e.to_string())?;
    }
    wtr.flush().map_err(|e| e.to_string())
}

pub fn export_motif_csv(res: &MotifAnalysisResult, path: &Path) -> Result<(), String> {
    let mut wtr = csv::Writer::from_path(path).map_err(|e| e.to_string())?;
    wtr.write_record(["Motif", "Pattern", "Count", "Positions", "Description"])
        .map_err(|e| e.to_string())?;
    for hit in &res.hits {
        let pos_list: Vec<String> = hit
            .sites
            .iter()
            .map(|s| format!("{}{}", s.seq_no, if s.strand_sense { "+" } else { "-" }))
            .collect();
        wtr.write_record([
            hit.motif.name.clone(),
            hit.motif.pattern.clone(),
            hit.sites.len().to_string(),
            pos_list.join("; "),
            hit.motif.description.clone(),
        ])
        .map_err(|e| e.to_string())?;
    }
    wtr.flush().map_err(|e| e.to_string())
}

pub fn format_primer_pair_report(doc: &SequenceDocument, pair: &PrimerPairAnalysis) -> String {
    let mut out = String::new();
    let ts = Local::now().format("%Y-%m-%d %H:%M:%S");
    out.push_str(&format!(
        "=== Primer Analysis Report (primerMAN) ===\nDate: {}\nSequence: {} ({} bp)\n\n",
        ts,
        doc.name,
        doc.active_seq().len()
    ));
    out.push_str(&format!(
        "Pair Rating: {:.1} | Product Size: {} bp | Product Tm: {:.1} °C | Ta Opt: {:.1} °C\n\n",
        pair.pair_rating, pair.product_length, pair.product_tm, pair.ta_opt
    ));
    out.push_str(&format_single_primer_section("Sense Primer", &pair.sense));
    out.push('\n');
    out.push_str(&format_single_primer_section("Anti-sense Primer", &pair.antisense));
    out.push_str("\n--- Cross Dimers ---\n");
    if pair.cross_dimers.is_empty() {
        out.push_str("No cross dimers found.\n");
    } else {
        for (i, d) in pair.cross_dimers.iter().take(5).enumerate() {
            out.push_str(&format!(
                "#{} dG = {:.2} kcal/mol{}\n{}\n\n",
                i + 1,
                d.dg,
                if d.is_3prime { " (3' end)" } else { "" },
                d.diagram_lines.join("\n")
            ));
        }
    }
    out
}

fn format_single_primer_section(title: &str, p: &PrimerAnalysis) -> String {
    format!(
        "--- {} ---\nSeq (5'->3'): {}\nPos: {} | Len: {} bp | Tm: {:.1} °C | GC%: {:.1}% | Degeneracy: {}\nRating: {:.1} | MW: {:.1} g/mol | nmol/OD: {:.2} | ug/OD: {:.2}\nHairpin dG: {:.2} ({}) | Dimer dG: {:.2} ({}) | False Priming dG: {:.2} ({})\n",
        title,
        p.sequence,
        p.seq_no,
        p.length,
        p.tm,
        p.gc_percent,
        p.degeneracy,
        p.rating,
        p.optical.mw,
        p.optical.nmol_per_od,
        p.optical.ug_per_od,
        p.worst_hairpin_dg(),
        p.hairpins.len(),
        p.worst_dimer_dg(),
        p.dimers.len(),
        p.worst_false_priming_dg(),
        p.false_primings.len()
    )
}

pub fn export_order_form_txt(form: &SynthesisOrderForm, path: &Path) -> Result<(), String> {
    let ts = Local::now().format("%Y-%m-%d %H:%M");
    let mut out = format!(
        "========================================================\n  {}\n  Date: {}\n========================================================\n\nSHIP TO:\n{}\nPhone: {}   Fax: {}   Email: {}\n\nBILL TO:\n{}\nPhone: {}   Fax: {}   Email: {}\nAccount No: {}\n\nOLIGOS:\n{:<4} {:<20} {:<6} {:<10} {:<10} {}\n",
        form.title,
        ts,
        form.ship_to_address,
        form.ship_phone,
        form.ship_fax,
        form.ship_email,
        form.bill_to_address,
        form.bill_phone,
        form.bill_fax,
        form.bill_email,
        form.account_no,
        "#",
        "Name",
        "Len",
        "Scale",
        "Purif.",
        "Sequence (5'->3')"
    );
    for (i, o) in form.oligos.iter().enumerate() {
        out.push_str(&format!(
            "{:<4} {:<20} {:<6} {:<10} {:<10} {}\n",
            i + 1,
            o.name,
            o.sequence.len(),
            o.scale,
            o.purification,
            o.sequence
        ));
    }
    out.push_str(&format!("\nREMARKS:\n{}\n", form.remarks));
    std::fs::write(path, out).map_err(|e| e.to_string())
}
