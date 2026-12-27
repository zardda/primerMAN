use crate::ko::config::WHEATSCAB_URL;
use crate::ko::engine::{products, DesignOutcome, MetaInfo, PROD_COLS, ROW_COLS};
use crate::ko::mut_primer::{mut_rows, MutResult, MUT_COLS};
use anyhow::Result;
use rust_xlsxwriter::{Color, Format, FormatAlign, Workbook};
use std::collections::BTreeSet;

pub fn export_ko_csv(results: &[DesignOutcome]) -> Result<Vec<u8>> {
    let mut buf = Vec::new();
    // UTF-8 BOM for Excel compatibility
    buf.extend_from_slice(&[0xEF, 0xBB, 0xBF]);
    {
        let mut wtr = csv::Writer::from_writer(&mut buf);
        let mut head: Vec<&str> = Vec::with_capacity(1 + ROW_COLS.len() + PROD_COLS.len());
        head.push("基因");
        head.extend_from_slice(&ROW_COLS);
        head.extend_from_slice(&PROD_COLS);
        wtr.write_record(&head)?;

        let blanks = vec![String::new(); ROW_COLS.len()];
        for outcome in results {
            match outcome {
                DesignOutcome::Failed(f) => {
                    let mut row = Vec::with_capacity(head.len());
                    row.push(f.gene.clone());
                    row.extend_from_slice(&blanks);
                    row.push("设计失败".to_string());
                    row.push(f.error.clone());
                    wtr.write_record(&row)?;
                }
                DesignOutcome::Ok(r) => {
                    for pr in &r.rows {
                        let mut row = Vec::with_capacity(head.len());
                        row.push(r.gene.clone());
                        row.extend(pr.as_cells());
                        row.push(String::new());
                        row.push(String::new());
                        wtr.write_record(&row)?;
                    }
                    for (nm, ln) in products(r) {
                        let mut row = Vec::with_capacity(head.len());
                        row.push(r.gene.clone());
                        row.extend_from_slice(&blanks);
                        row.push(nm.to_string());
                        row.push(ln.to_string());
                        wtr.write_record(&row)?;
                    }
                }
            }
        }
        wtr.flush()?;
    }
    Ok(buf)
}

pub fn export_ko_xlsx(results: &[DesignOutcome], meta: &MetaInfo) -> Result<Vec<u8>> {
    let mut wb = Workbook::new();
    let hdr_fmt = Format::new()
        .set_bold()
        .set_font_color(Color::White)
        .set_background_color(Color::RGB(0x4472C4))
        .set_align(FormatAlign::Center);

    // Sheet 1: 引物
    let ws = wb.add_worksheet();
    ws.set_name("引物")?;
    ws.write_string_with_format(0, 0, "基因", &hdr_fmt)?;
    for (ci, col) in ROW_COLS.iter().enumerate() {
        ws.write_string_with_format(0, (ci + 1) as u16, *col, &hdr_fmt)?;
    }
    let widths1: [f64; 18] = [
        14.0, 6.0, 52.0, 52.0, 30.0, 9.0, 6.0, 6.0, 10.0, 11.0, 11.0, 8.0, 8.0, 9.0, 9.0, 10.0,
        7.0, 22.0,
    ];
    for (i, w) in widths1.iter().enumerate() {
        ws.set_column_width(i as u16, *w)?;
    }
    let mut row_i = 1u32;
    for outcome in results {
        let DesignOutcome::Ok(r) = outcome else {
            continue;
        };
        for pr in &r.rows {
            ws.write_string(row_i, 0, &r.gene)?;
            for (ci, cell) in pr.as_cells().iter().enumerate() {
                ws.write_string(row_i, (ci + 1) as u16, cell)?;
            }
            row_i += 1;
        }
    }
    ws.set_freeze_panes(1, 0)?;

    // Sheet 2: 产物与风险
    let ws2 = wb.add_worksheet();
    ws2.set_name("产物与风险")?;
    let heads2 = [
        "基因",
        "P1 1F-2R",
        "P2 3F-4R",
        "5F-6R",
        "7F-8R(WT)",
        "2R距基因",
        "3F距基因",
        "风险提示",
    ];
    for (ci, h) in heads2.iter().enumerate() {
        ws2.write_string_with_format(0, ci as u16, *h, &hdr_fmt)?;
    }
    let widths2: [f64; 8] = [14.0, 12.0, 12.0, 10.0, 13.0, 11.0, 11.0, 60.0];
    for (i, w) in widths2.iter().enumerate() {
        ws2.set_column_width(i as u16, *w)?;
    }
    for (ri, outcome) in results.iter().enumerate() {
        let ridx = (ri + 1) as u32;
        match outcome {
            DesignOutcome::Failed(f) => {
                ws2.write_string(ridx, 0, &f.gene)?;
                ws2.write_string(ridx, 7, &f.error)?;
            }
            DesignOutcome::Ok(r) => {
                ws2.write_string(ridx, 0, &r.gene)?;
                ws2.write_number(ridx, 1, r.p1_len as f64)?;
                ws2.write_number(ridx, 2, r.p2_len as f64)?;
                ws2.write_number(ridx, 3, r.p56_len as f64)?;
                ws2.write_number(ridx, 4, r.wt_len as f64)?;
                ws2.write_number(ridx, 5, r.margin_2r as f64)?;
                ws2.write_number(ridx, 6, r.margin_3f as f64)?;
                ws2.write_string(ridx, 7, &r.warnings.join("；"))?;
            }
        }
    }
    ws2.set_freeze_panes(1, 0)?;

    // Sheet 3: 元信息
    let ws3 = wb.add_worksheet();
    ws3.set_name("元信息")?;
    ws3.write_string_with_format(0, 0, "项", &hdr_fmt)?;
    ws3.write_string_with_format(0, 1, "值", &hdr_fmt)?;
    ws3.set_column_width(0, 20.0)?;
    ws3.set_column_width(1, 66.0)?;

    let first_ok = results.iter().find_map(|o| o.as_ok());
    let mk = first_ok.map(|r| r.marker.as_str()).unwrap_or("");
    let tails = first_ok
        .map(|r| (r.tails.0.as_str(), r.tails.1.as_str()))
        .unwrap_or(("", ""));
    let ign_all: BTreeSet<&str> = results
        .iter()
        .flat_map(|o| match o {
            DesignOutcome::Ok(r) => r.ignored_tx.iter().map(|s| s.as_str()).collect::<Vec<_>>(),
            DesignOutcome::Failed(f) => f.ignored_tx.iter().map(|s| s.as_str()).collect::<Vec<_>>(),
        })
        .collect();
    let ign_s = if ign_all.is_empty() {
        "无".to_string()
    } else {
        ign_all.into_iter().collect::<Vec<_>>().join("、")
    };
    let mk_line = if !mk.is_empty() {
        format!("{}（2R 5′ +{} nt、3F 5′ +{} nt）", mk, tails.0.len(), tails.1.len())
    } else {
        "未记录".to_string()
    };
    let meta_rows = [
        ("工具版本", meta.version.clone()),
        (
            "Tm/二级结构后端",
            format!("{} {} ({})", meta.backend, meta.backend_ver, meta.source),
        ),
        ("设计日期", meta.date.clone()),
        ("基因组", meta.genome.clone()),
        ("筛选标记盒", mk_line),
        ("2R 5′ 同源臂", tails.0.to_string()),
        ("3F 5′ 同源臂", tails.1.to_string()),
        ("已忽略转录本", ign_s),
        ("设计规则", meta.rules.clone()),
        ("参考数据库", WHEATSCAB_URL.to_string()),
        (
            "提示",
            "两种后端 Tm 绝对值可差 0.5–1 ℃，方法部分请写明后端".to_string(),
        ),
    ];
    for (i, (k, v)) in meta_rows.iter().enumerate() {
        let ridx = (i + 1) as u32;
        ws3.write_string(ridx, 0, *k)?;
        ws3.write_string(ridx, 1, v)?;
    }

    Ok(wb.save_to_buffer()?)
}

pub fn export_mut_csv(res: &MutResult) -> Result<Vec<u8>> {
    let mut buf = Vec::new();
    buf.extend_from_slice(&[0xEF, 0xBB, 0xBF]);
    {
        let mut wtr = csv::Writer::from_writer(&mut buf);
        wtr.write_record(MUT_COLS)?;
        for row in mut_rows(res) {
            wtr.write_record(&row)?;
        }
        wtr.flush()?;
    }
    Ok(buf)
}

pub fn export_mut_xlsx(res: &MutResult) -> Result<Vec<u8>> {
    let mut wb = Workbook::new();
    let hdr_fmt = Format::new()
        .set_bold()
        .set_font_color(Color::White)
        .set_background_color(Color::RGB(0x2C4457))
        .set_align(FormatAlign::Center);
    let ws = wb.add_worksheet();
    ws.set_name("回补点突变引物")?;
    for (ci, col) in MUT_COLS.iter().enumerate() {
        ws.write_string_with_format(0, ci as u16, *col, &hdr_fmt)?;
    }
    let widths: [f64; 22] = [
        13.0, 14.0, 9.0, 12.0, 24.0, 42.0, 46.0, 7.0, 9.0, 10.0, 8.0, 9.0, 9.0, 7.0, 8.0, 8.0,
        6.0, 7.0, 10.0, 10.0, 14.0, 36.0,
    ];
    for (i, w) in widths.iter().enumerate() {
        ws.set_column_width(i as u16, *w)?;
    }
    for (ri, row) in mut_rows(res).iter().enumerate() {
        let ridx = (ri + 1) as u32;
        for (ci, cell) in row.iter().enumerate() {
            ws.write_string(ridx, ci as u16, cell)?;
        }
    }
    ws.set_freeze_panes(1, 0)?;
    Ok(wb.save_to_buffer()?)
}
