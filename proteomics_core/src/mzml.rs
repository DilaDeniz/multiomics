//! mzML spectrum parser.
//!
//! Streaming XML parse via quick-xml. Decodes base64 + optional zlib-compressed
//! binary arrays. Handles both 32-bit and 64-bit float encodings.
//!
//! HUPO-PSI CV terms used:
//! - MS:1000511 → ms level
//! - MS:1000016 → scan start time (minutes)
//! - MS:1000744 → selected ion m/z
//! - MS:1000041 → charge state
//! - MS:1000514 → m/z array
//! - MS:1000515 → intensity array
//! - MS:1000521 → 32-bit float
//! - MS:1000523 → 64-bit float
//! - MS:1000574 → zlib compression
//! - MS:1000576 → no compression

use std::collections::HashMap;
use std::io::Read;

use anyhow::{bail, Context, Result};
use base64::{engine::general_purpose::STANDARD as B64, Engine};
use flate2::read::ZlibDecoder;
use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;

use crate::types::Spectrum;

/// A `<cvParam>`.
#[derive(Clone)]
struct CvParam {
    accession: String,
    value: String,
    in_seconds: bool,
}

/// The `<binaryDataArray>` being read.
#[derive(Default)]
struct BinaryArray {
    is_mz: bool,
    is_intensity: bool,
    zlib: bool,
    is_64bit: bool,
    unsupported: Option<String>,
    text: Vec<u8>,
}

/// Parse all spectra from an mzML byte slice, in file order.
///
/// Truncated files, files that are not mzML and compression methods other than
/// zlib are errors. A spectrum whose m/z and intensity arrays differ in length
/// is returned without peaks.
pub fn parse_mzml(data: &[u8]) -> Result<Vec<Spectrum>> {
    let mut reader = Reader::from_reader(data);
    reader.config_mut().trim_text(true);

    let mut spectra: Vec<Spectrum> = Vec::new();
    let mut current: Option<Spectrum> = None;
    let mut array: Option<BinaryArray> = None;
    let mut in_binary = false;
    let (mut root_seen, mut root_closed) = (false, false);
    // Parameters shared by many spectra are written once and referred to by id.
    let mut groups: HashMap<String, Vec<CvParam>> = HashMap::new();
    let mut open_group: Option<String> = None;

    let mut buf = Vec::new();
    loop {
        match reader.read_event_into(&mut buf).context("mzML parse error")? {
            // `<cvParam/>` and `<cvParam></cvParam>` mean the same.
            Event::Start(ref e) | Event::Empty(ref e) => match e.name().as_ref() {
                "mzML" => root_seen = true,
                "spectrum" => {
                    // Native scan number from `id="... scan=NNN"` (Thermo / ProteoWizard).
                    let scan = attr_str(e, "id").and_then(|id| scan_from_native_id(&id));
                    current = Some(Spectrum { scan: scan.unwrap_or(0), ..Spectrum::default() });
                }
                "referenceableParamGroup" => open_group = attr_str(e, "id"),
                "referenceableParamGroupRef" => {
                    let id = attr_str(e, "ref").unwrap_or_default();
                    for param in groups.get(&id).into_iter().flatten() {
                        apply(param, current.as_mut(), array.as_mut());
                    }
                }
                "cvParam" => {
                    let param = cv_param(e);
                    match &open_group {
                        Some(id) => groups.entry(id.clone()).or_default().push(param),
                        None => apply(&param, current.as_mut(), array.as_mut()),
                    }
                }
                "binaryDataArray" => array = Some(BinaryArray::default()),
                "binary" => in_binary = true,
                _ => {}
            },

            Event::Text(ref e) if in_binary => {
                if let Some(array) = array.as_mut() {
                    array.text.extend_from_slice(e.as_bytes());
                }
            }

            Event::End(ref e) => match e.name().as_ref() {
                "mzML" => root_closed = true,
                "binary" => in_binary = false,
                "referenceableParamGroup" => open_group = None,
                "binaryDataArray" => {
                    if let (Some(spec), Some(array)) = (current.as_mut(), array.take()) {
                        store(spec, array)?;
                    }
                }
                "spectrum" => {
                    if let Some(mut spec) = current.take() {
                        if spec.scan == 0 {
                            spec.scan = spectra.len() as u32 + 1;
                        }
                        if spec.mz.len() != spec.intensity.len() {
                            log::warn!(
                                "scan {}: {} m/z values but {} intensities; its peaks are ignored",
                                spec.scan,
                                spec.mz.len(),
                                spec.intensity.len()
                            );
                            spec.mz.clear();
                            spec.intensity.clear();
                        }
                        spectra.push(spec);
                    }
                }
                _ => {}
            },

            Event::Eof => break,
            _ => {}
        }
        buf.clear();
    }

    if !root_seen {
        bail!("not an mzML file: it has no <mzML> element");
    }
    if !root_closed {
        bail!("the mzML file is truncated: </mzML> is missing");
    }
    Ok(spectra)
}

fn cv_param(e: &BytesStart) -> CvParam {
    // The unit is declared per value: UO:0000010 is second, UO:0000031 minute.
    let in_seconds = attr_str(e, "unitAccession").as_deref() == Some("UO:0000010")
        || attr_str(e, "unitName").as_deref() == Some("second");
    CvParam {
        accession: attr_str(e, "accession").unwrap_or_default(),
        value: attr_str(e, "value").unwrap_or_default(),
        in_seconds,
    }
}

/// Apply a parameter to the open binary array or, outside of one, the spectrum.
fn apply(param: &CvParam, spectrum: Option<&mut Spectrum>, array: Option<&mut BinaryArray>) {
    let value = param.value.as_str();
    if let Some(array) = array {
        match param.accession.as_str() {
            "MS:1000514" => array.is_mz = true,
            "MS:1000515" => array.is_intensity = true,
            "MS:1000574" => array.zlib = true,
            "MS:1000521" => array.is_64bit = false,
            "MS:1000523" => array.is_64bit = true,
            // MS-Numpress, alone or followed by zlib or zstd.
            a @ ("MS:1002312" | "MS:1002313" | "MS:1002314" | "MS:1002746" | "MS:1002747"
            | "MS:1002748") => array.unsupported = Some(format!("MS-Numpress ({a})")),
            _ => {}
        }
    } else if let Some(spec) = spectrum {
        match param.accession.as_str() {
            "MS:1000511" => spec.ms_level = value.parse().unwrap_or(0),
            "MS:1000016" => {
                let rt: f32 = value.parse().unwrap_or(0.0);
                spec.rt = if param.in_seconds { rt } else { rt * 60.0 };
            }
            "MS:1000744" => spec.precursor_mz = value.parse().unwrap_or(0.0),
            "MS:1000041" => spec.precursor_z = value.parse().unwrap_or(0),
            _ => {}
        }
    }
}

/// Decode a finished binary array into the spectrum.
fn store(spec: &mut Spectrum, array: BinaryArray) -> Result<()> {
    if !array.is_mz && !array.is_intensity {
        return Ok(());
    }
    if let Some(method) = array.unsupported {
        bail!("{method} compression is not supported; convert the file with zlib compression");
    }
    let values = decode_binary(&array.text, array.zlib, !array.is_64bit)
        .with_context(|| format!("scan {}: damaged binary data", spec.scan))?;
    if array.is_mz {
        spec.mz = values;
    } else {
        spec.intensity = values;
    }
    Ok(())
}

/// Decode a base64-encoded, optionally zlib-compressed binary array.
fn decode_binary(raw: &[u8], zlib: bool, is_32bit: bool) -> Result<Vec<f32>> {
    // Strip whitespace that can appear inside <binary>.
    let clean: Vec<u8> = raw
        .iter()
        .copied()
        .filter(|b| !b.is_ascii_whitespace())
        .collect();
    if clean.is_empty() {
        return Ok(vec![]);
    }

    let decoded = B64.decode(&clean).context("base64 decode")?;

    let bytes: Vec<u8> = if zlib {
        let mut dec = ZlibDecoder::new(&decoded[..]);
        let mut out = Vec::new();
        dec.read_to_end(&mut out).context("zlib decompress")?;
        out
    } else {
        decoded
    };

    if is_32bit {
        Ok(bytes
            .chunks_exact(4)
            .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
            .collect())
    } else {
        Ok(bytes
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]) as f32)
            .collect())
    }
}

/// Extract the scan number from an mzML native ID such as
/// `controllerType=0 controllerNumber=1 scan=1234`.
fn scan_from_native_id(id: &str) -> Option<u32> {
    id.split_whitespace()
        .find_map(|kv| kv.strip_prefix("scan="))
        .and_then(|n| n.parse().ok())
}

fn attr_str(e: &BytesStart, name: &str) -> Option<String> {
    e.attributes()
        .filter_map(|a| a.ok())
        .find(|a| a.key.as_ref() == name)
        .map(|a| a.value.into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINIMAL_MZML: &[u8] = br#"<?xml version="1.0"?>
<mzML>
  <run>
    <spectrumList count="2">
      <spectrum index="0" id="scan=1" defaultArrayLength="3">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000016" value="0.5"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000576"/>
            <cvParam accession="MS:1000521"/>
            <binary>AAAAQAAAAEAAAABI</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000576"/>
            <cvParam accession="MS:1000521"/>
            <binary>AAAAQAAAAEAAAABi</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="1" id="scan=2" defaultArrayLength="0">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000016" value="1.0"/>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam accession="MS:1000744" value="450.23"/>
                <cvParam accession="MS:1000041" value="2"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000576"/>
            <cvParam accession="MS:1000521"/>
            <binary></binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000576"/>
            <cvParam accession="MS:1000521"/>
            <binary></binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

    #[test]
    fn parse_ms_levels() {
        let spectra = parse_mzml(MINIMAL_MZML).expect("parse");
        assert_eq!(spectra.len(), 2);
        assert_eq!(spectra[0].ms_level, 1);
        assert_eq!(spectra[1].ms_level, 2);
    }

    #[test]
    fn parse_retention_time() {
        let spectra = parse_mzml(MINIMAL_MZML).expect("parse");
        // 0.5 minutes → 30 seconds
        assert!((spectra[0].rt - 30.0).abs() < 0.1);
        assert!((spectra[1].rt - 60.0).abs() < 0.1);
    }

    #[test]
    fn parse_precursor() {
        let spectra = parse_mzml(MINIMAL_MZML).expect("parse");
        assert!((spectra[1].precursor_mz - 450.23).abs() < 0.01);
        assert_eq!(spectra[1].precursor_z, 2);
    }

    /// One MS2 spectrum with peaks 100, 200 and intensities 1, 2; `mz` and
    /// `intensity` describe the encoding, as `(parameters, base64 text)`.
    fn document(groups: &str, mz: (&str, &str), intensity: (&str, &str)) -> String {
        let array = |(params, data): (&str, &str)| {
            format!("<binaryDataArray>{params}<binary>{data}</binary></binaryDataArray>")
        };
        format!(
            "<mzML>{groups}<run><spectrumList><spectrum id=\"scan=7\">\
             <cvParam accession=\"MS:1000511\" value=\"2\"></cvParam>\
             <binaryDataArrayList>{}{}</binaryDataArrayList></spectrum></spectrumList></run></mzML>",
            array(mz),
            array(intensity)
        )
    }

    fn param(accession: &str) -> String {
        format!("<cvParam accession=\"{accession}\"/>")
    }

    fn encode32(v: &[f32]) -> String {
        B64.encode(v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>())
    }

    #[test]
    fn decodes_zlib_doubles_and_plain_floats() {
        use std::io::Write;
        let raw: Vec<u8> = [100.0f64, 200.0].iter().flat_map(|x| x.to_le_bytes()).collect();
        let mut z = flate2::write::ZlibEncoder::new(Vec::new(), Default::default());
        z.write_all(&raw).unwrap();
        let mz = B64.encode(z.finish().unwrap());
        let mz_params = param("MS:1000514") + &param("MS:1000574") + &param("MS:1000523");
        let int_params = param("MS:1000515") + &param("MS:1000576") + &param("MS:1000521");
        let doc = document("", (&mz_params, &mz), (&int_params, &encode32(&[1.0, 2.0])));
        let s = &parse_mzml(doc.as_bytes()).unwrap()[0];
        assert_eq!((s.scan, s.ms_level), (7, 2), "parameters may use separate end tags");
        assert_eq!((&s.mz[..], &s.intensity[..]), (&[100.0, 200.0][..], &[1.0, 2.0][..]));
    }

    #[test]
    fn shared_parameter_groups_are_applied() {
        let group = |id: &str, params: String| {
            format!("<referenceableParamGroup id=\"{id}\">{params}</referenceableParamGroup>")
        };
        let groups = format!(
            "<referenceableParamGroupList>{}{}</referenceableParamGroupList>",
            group("mz", param("MS:1000514") + &param("MS:1000521")),
            group("int", param("MS:1000515") + &param("MS:1000521")),
        );
        let (mz, int) = (encode32(&[100.0, 200.0]), encode32(&[1.0, 2.0]));
        let doc = document(
            &groups,
            ("<referenceableParamGroupRef ref=\"mz\"/>", &mz),
            ("<referenceableParamGroupRef ref=\"int\"/>", &int),
        );
        let s = &parse_mzml(doc.as_bytes()).unwrap()[0];
        assert_eq!((&s.mz[..], &s.intensity[..]), (&[100.0, 200.0][..], &[1.0, 2.0][..]));
    }

    #[test]
    fn unsupported_or_damaged_files_are_errors() {
        let mz = param("MS:1000514") + &param("MS:1000521");
        let int = param("MS:1000515") + &param("MS:1000521");
        let peaks = encode32(&[1.0, 2.0]);
        let numpress = mz.clone() + &param("MS:1002312");
        let doc = document("", (&numpress, &peaks), (&int, &peaks));
        assert!(parse_mzml(doc.as_bytes()).unwrap_err().to_string().contains("umpress"));
        let whole = document("", (&mz, &peaks), (&int, &peaks));
        assert!(parse_mzml(&whole.as_bytes()[..whole.len() / 2]).is_err(), "truncated");
        assert!(parse_mzml(b"scan\tmz\n1\t2\n").is_err(), "not mzML");
        let unequal = document("", (&mz, &peaks), (&int, &encode32(&[1.0])));
        assert!(parse_mzml(unequal.as_bytes()).unwrap()[0].mz.is_empty(), "peaks without intensities");
    }
}
