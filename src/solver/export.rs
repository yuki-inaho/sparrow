//! Common final-result export for both polygon and raster algorithms.

use super::{RunResult, adapter};
use anyhow::{Context, Result, ensure};
use std::fs::{self, File};
use std::path::Path;
use svg::Document;
use svg::node::element::path::Data;
use svg::node::element::{Definitions, Group, Path as SvgPath, Rectangle, Use};

/// Input names are labels, never relative or absolute output paths.
pub fn safe_name(name: &str) -> String {
    let name: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if name.is_empty() {
        "instance".into()
    } else {
        name
    }
}

pub fn write_result(result: &RunResult, output_dir: &Path) -> Result<()> {
    fs::create_dir_all(output_dir).context("could not create output directory")?;
    let stem = format!("final_{}", safe_name(&result.output.instance.name));
    serde_json::to_writer_pretty(
        File::create(output_dir.join(format!("{stem}.json")))?,
        &result.output,
    )?;
    serde_json::to_writer_pretty(
        File::create(output_dir.join(format!("{stem}.metrics.json")))?,
        &result.metrics,
    )?;
    svg::save(output_dir.join(format!("{stem}.svg")), &render(result)?)?;
    if let Some(paper) = &result.paper_result {
        let input = adapter::to_paper_instance(&result.output.instance)?;
        serde_json::to_writer_pretty(
            File::create(output_dir.join(format!("{stem}.paper.json")))?,
            &serde_json::json!({"schema_version":1, "instance":input, "solution":paper}),
        )?;
    }
    Ok(())
}

fn render(result: &RunResult) -> Result<Document> {
    let width = result.output.solution.strip_width;
    let height = result.output.instance.strip_height;
    ensure!(
        width.is_finite() && height.is_finite() && width > 0.0 && height > 0.0,
        "invalid SVG strip dimensions"
    );
    let margin = width.max(height) * 0.01;
    let mut definitions = Definitions::new();
    for item in &result.output.instance.items {
        // Sparrow supports the same connected polygon shapes used by this
        // exporter. Holes use even-odd filling and retain their exact rings.
        let rings = adapter::shape_rings(&item.base.shape)?;
        let mut data = Data::new();
        for ring in rings {
            if let Some((first, rest)) = ring.split_first() {
                data = data.move_to((first[0], first[1]));
                for point in rest {
                    data = data.line_to((point[0], point[1]));
                }
                data = data.close();
            }
        }
        definitions = definitions.add(
            SvgPath::new()
                .set("id", format!("item_{}", item.base.id))
                .set("d", data)
                .set("fill-rule", "evenodd"),
        );
    }
    let colors = [
        "#76a8da", "#d7a66b", "#88b58c", "#bb95c8", "#e39593", "#8ebfc4",
    ];
    let mut group = Group::new()
        .set("transform", format!("translate(0,{height}) scale(1,-1)"))
        .set("stroke", "#263442")
        .set("stroke-width", width.max(height) * 0.0007);
    group = group.add(
        Rectangle::new()
            .set("width", width)
            .set("height", height)
            .set("fill", "#f7f8fa"),
    );
    for (index, placed) in result
        .output
        .solution
        .layout
        .placed_items
        .iter()
        .enumerate()
    {
        let t = &placed.transformation;
        let reflected = if t.reflected { " scale(1,-1)" } else { "" };
        group = group.add(
            Use::new()
                .set("href", format!("#item_{}", placed.item_id))
                .set(
                    "transform",
                    format!(
                        "translate({},{}) rotate({}){reflected}",
                        t.translation.0, t.translation.1, t.rotation
                    ),
                )
                .set("fill", colors[index % colors.len()]),
        );
    }
    Ok(Document::new()
        .set(
            "viewBox",
            (
                -margin,
                -margin,
                width + 2.0 * margin,
                height + 2.0 * margin,
            ),
        )
        .set("role", "img")
        .set(
            "aria-label",
            format!(
                "{} packing of {}",
                result.metrics.algorithm, result.output.instance.name
            ),
        )
        .add(definitions)
        .add(group))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn names_cannot_escape_output_directory() {
        assert_eq!(safe_name("../../escape"), "______escape");
        assert_eq!(safe_name(""), "instance");
    }
}
