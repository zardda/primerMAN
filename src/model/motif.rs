use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
struct RawMotifJson {
    name: String,
    pattern: String,
    description: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BioMotif {
    pub name: String,
    pub pattern: String,
    pub description: String,
    pub selected: bool,
}

pub fn load_embedded_motifs() -> Vec<BioMotif> {
    const RAW: &str = include_str!("../../assets/motifs.json");
    let raw: Vec<RawMotifJson> =
        serde_json::from_str(RAW).expect("embedded motifs.json must be valid");
    raw.into_iter()
        .map(|r| BioMotif {
            name: r.name,
            pattern: r.pattern.to_ascii_uppercase(),
            description: r.description,
            selected: true,
        })
        .collect()
}
