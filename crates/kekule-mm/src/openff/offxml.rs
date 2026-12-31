use crate::openff::DeclaredChargeModel;
use crate::openff::{parameters::*, Result};
use crate::{ForceFieldError, ForceFieldErrorKind};
use kekule_chem::{query::QueryGraph, smarts, substructure::TaggedQuery};
use kekule_core::units::{Angle, Length, MolarEnergy};
use roxmltree::Node;
use std::{collections::BTreeSet, path::Path};

mod quantity;
pub(crate) use quantity::parse_quantity;
use quantity::{UnitScale, E_CHARGE, KJ_PER_MOL, KJ_PER_MOL_NM2, KJ_PER_MOL_RAD2, NM, RAD};

fn error(detail: impl std::fmt::Display) -> ForceFieldError {
    ForceFieldError::new(ForceFieldErrorKind::ForceField, detail)
}

fn invalid(
    detail: impl std::fmt::Display,
    source: impl std::error::Error + Send + Sync + 'static,
) -> ForceFieldError {
    ForceFieldError::caused(ForceFieldErrorKind::ForceField, detail, source)
}

/// Names an OFFXML element in a failure, such as `bond parameter "b1"` or
/// `element "Bonds"`.
fn describe(n: Node<'_, '_>) -> String {
    let tag = n.tag_name().name();
    let kind = match tag {
        "Bond" => "bond parameter",
        "Angle" => "angle parameter",
        "Proper" => "proper torsion parameter",
        "Improper" => "improper torsion parameter",
        "Atom" => "vdW parameter",
        "Constraint" => "constraint",
        "LibraryCharge" => "library charge",
        _ => return format!("element {tag:?}"),
    };
    match (n.attribute("id"), n.attribute("smirks")) {
        (Some(id), _) if !id.is_empty() => format!("{kind} {id:?}"),
        (_, Some(smirks)) => format!("the {kind} with SMIRKS {smirks:?}"),
        _ => format!("the {kind} without an ID"),
    }
}

/// [`describe`] at the start of a sentence.
fn subject(n: Node<'_, '_>) -> String {
    let text = describe(n);
    let mut characters = text.chars();
    match characters.next() {
        Some(first) => first.to_uppercase().chain(characters).collect(),
        None => String::new(),
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Rule<P> {
    pub query: QueryGraph,
    pub parameter: P,
}
#[derive(Debug, Clone)]
pub(crate) struct LibraryCharge {
    pub source: ParameterIdentity,
    pub charges: Vec<f64>,
}

/// The OFFXML rule a parameter came from, to name it in failures.
pub(crate) trait Sourced {
    fn identity(&self) -> &ParameterIdentity;
}
macro_rules! sourced {
    ($($parameter:ty),*) => {$(
        impl Sourced for $parameter {
            fn identity(&self) -> &ParameterIdentity {
                &self.source
            }
        }
    )*};
}
sourced!(
    BondParameter,
    AngleParameter,
    TorsionParameter,
    VdwParameter,
    LibraryCharge
);
impl Sourced for (ParameterIdentity, Option<Length>) {
    fn identity(&self) -> &ParameterIdentity {
        &self.0
    }
}

/// Names a parameter in a failure: `parameter "b1"`, or by its SMIRKS
/// pattern when the rule has no ID.
pub(crate) fn parameter_name(identity: &ParameterIdentity) -> String {
    if identity.id.is_empty() {
        format!("the parameter with SMIRKS {:?}", identity.smirks)
    } else {
        format!("parameter {:?}", identity.id)
    }
}
/// A compiled SMIRNOFF force field supporting the functional forms in Rosemary.
///
/// Unsupported handlers, units, interpolation, or potentials fail explicitly.
/// The packaged Rosemary release is `openff-3.0.0-rc1` (2026-11-02), with rigid
/// OPC3 water and its ions. NAGL weights are loaded separately.
#[derive(Debug, Clone)]
pub struct ForceField {
    pub(crate) bonds: Vec<Rule<BondParameter>>,
    pub(crate) angles: Vec<Rule<AngleParameter>>,
    pub(crate) propers: Vec<Rule<TorsionParameter>>,
    pub(crate) impropers: Vec<Rule<TorsionParameter>>,
    pub(crate) constraints: Vec<Rule<(ParameterIdentity, Option<Length>)>>,
    pub(crate) vdw: Vec<Rule<VdwParameter>>,
    pub(crate) library: Vec<Rule<LibraryCharge>>,
    pub(crate) settings: NonbondedSettings,
    pub(crate) charge_model: Option<DeclaredChargeModel>,
}
impl ForceField {
    /// The NAGL model the NAGLCharges handler declares, if it has one.
    pub fn charge_model(&self) -> Option<&DeclaredChargeModel> {
        self.charge_model.as_ref()
    }

    /// Append compiled rules with last-match-wins precedence, preserving their IDs.
    ///
    /// Both fields must use compatible nonbonded settings. Only length conversion
    /// roundoff (8 machine epsilons relative) is allowed; the first values remain.
    /// Two declared NAGL models must match; an absent declaration does not erase
    /// an existing one. Failure leaves this force field unchanged. This composes
    /// complete supported documents, not arbitrary partial handler fragments.
    ///
    /// # Errors
    ///
    /// [`ForceFieldErrorKind::Composition`] if the nonbonded settings or the declared
    /// NAGL models differ.
    pub fn append(&mut self, other: &Self) -> Result<()> {
        if !compatible_settings(&self.settings, &other.settings) {
            return Err(ForceFieldError::new(
                ForceFieldErrorKind::Composition,
                "Cannot combine the force fields. Their nonbonded settings differ.",
            ));
        }
        if let (Some(a), Some(b)) = (self.charge_model(), other.charge_model()) {
            if a != b {
                return Err(ForceFieldError::new(
                    ForceFieldErrorKind::Composition,
                    "Cannot combine the force fields. They declare different NAGL models.",
                ));
            }
        }
        self.bonds.extend_from_slice(&other.bonds);
        self.angles.extend_from_slice(&other.angles);
        self.propers.extend_from_slice(&other.propers);
        self.impropers.extend_from_slice(&other.impropers);
        self.constraints.extend_from_slice(&other.constraints);
        self.vdw.extend_from_slice(&other.vdw);
        self.library.extend_from_slice(&other.library);
        if self.charge_model.is_none() {
            self.charge_model.clone_from(&other.charge_model);
        }
        Ok(())
    }

    /// Compile the bundled, version-pinned Rosemary preset.
    ///
    /// # Errors
    ///
    /// [`ForceFieldErrorKind::ForceField`] only if the bundled document fails to
    /// compile, which indicates a corrupted build.
    pub fn rosemary() -> Result<Self> {
        Self::from_offxml(include_str!("../../data/rosemary.offxml"))
    }

    /// Compile the bundled Lennard-Jones parameters and charges of monatomic
    /// Mg²⁺, Ca²⁺, Mn²⁺, Fe²⁺, Co²⁺, Ni²⁺, Cu²⁺, Zn²⁺, Sr²⁺, Cd²⁺, Ba²⁺ and Hg²⁺.
    ///
    /// They are the 12-6 compromise ("CM") set for OPC3 water, Rosemary's
    /// water model, from Table 4 of Z. Li, L. F. Song, P. Li and K. M. Merz,
    /// *J. Chem. Theory Comput.* 2020, 16, 4429
    /// (<https://doi.org/10.1021/acs.jctc.0c00194>). The set lies between
    /// those fitted to the ions' hydration free energies and to their
    /// distances from water oxygens, because no 12-6 potential reproduces
    /// both. It describes neither the charge transfer nor the preferred
    /// geometry of a metal site.
    ///
    /// The set is for [`Self::append`] to a force field with Rosemary's
    /// nonbonded settings:
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule_mm::openff::{ChargeMethod, ForceField};
    ///
    /// let mut force_field = ForceField::rosemary()?;
    /// force_field.append(&ForceField::divalent_ions_opc3()?)?;
    /// let zinc = smiles::read("[Zn+2]", &Default::default())?.topology;
    /// let parameters = force_field.parameterize(zinc, ChargeMethod::LibraryOnly)?;
    /// assert_eq!(parameters.charges(), &[2.0]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Self::rosemary`].
    pub fn divalent_ions_opc3() -> Result<Self> {
        Self::from_offxml(include_str!("../../data/divalent-ions-opc3.offxml"))
    }

    /// Read one UTF-8 OFFXML file and compile its supported rules.
    ///
    /// File paths are used literally, without registry lookup or network access.
    /// Neural charges require a compatible bundle matching `NAGLCharges`;
    /// complete library charges can be assigned without a bundle.
    ///
    /// ```no_run
    /// let force_field = kekule_mm::openff::ForceField::from_file("custom.offxml")?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`ForceFieldErrorKind::Io`] if the file cannot be read, otherwise as
    /// [`Self::from_offxml`], with the path attached.
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let xml = std::fs::read_to_string(path).map_err(|e| ForceFieldError::io(path, e))?;
        Self::from_offxml(&xml).map_err(|e| e.at_path(path))
    }
    /// Compile one SMIRNOFF 0.3 document with MDL aromaticity.
    ///
    /// Constraints, ImproperTorsions, LibraryCharges and NAGLCharges may be absent.
    /// Bonds, Angles, ProperTorsions, vdW and Electrostatics remain required.
    /// Without NAGL, every molecule must have complete library charges.
    /// Supported optional attributes use specification defaults.
    /// Unknown physics, attributes and section versions fail explicitly.
    ///
    /// # Errors
    ///
    /// [`ForceFieldErrorKind::ForceField`] if the XML is malformed, a SMIRKS pattern or
    /// quantity is invalid, or the document is outside the supported subset.
    pub fn from_offxml(xml: &str) -> Result<Self> {
        let document = roxmltree::Document::parse(xml)
            .map_err(|e| invalid("The force field is not well-formed XML.", e))?;
        let root = document.root_element();
        check_document(root)?;
        let sections = Sections::find(root)?;
        check_headers(&sections)?;
        let mut ff = Self {
            bonds: vec![],
            angles: vec![],
            propers: vec![],
            impropers: vec![],
            constraints: vec![],
            vdw: vec![],
            library: vec![],
            settings: nonbonded_settings(sections.vdw, sections.electrostatics)?,
            charge_model: sections.charge_model()?,
        };
        ff.compile_valence(&sections)?;
        ff.compile_torsions(&sections)?;
        ff.compile_nonbonded(&sections)?;
        Ok(ff)
    }

    /// The nonbonded policy from the vdW and Electrostatics handlers.
    pub fn nonbonded_settings(&self) -> &NonbondedSettings {
        &self.settings
    }
}

/// Checks the root element and every handler section's tag, uniqueness,
/// attributes, and child policy.
fn check_document(root: Node<'_, '_>) -> Result<()> {
    if root.tag_name().name() != "SMIRNOFF" || root.tag_name().namespace().is_some() {
        return Err(error("The root element is not SMIRNOFF."));
    }
    require(root, "version", "0.3")?;
    require(root, "aromaticity_model", "OEAroModel_MDL")?;
    allowed_attributes(root, &["version", "aromaticity_model"])?;
    let mut seen = BTreeSet::new();
    for node in root.children().filter(Node::is_element) {
        let tag = node.tag_name().name();
        if !matches!(
            tag,
            "Author"
                | "Date"
                | "Constraints"
                | "Bonds"
                | "Angles"
                | "ProperTorsions"
                | "ImproperTorsions"
                | "vdW"
                | "Electrostatics"
                | "LibraryCharges"
                | "NAGLCharges"
        ) {
            return Err(error(format!(
                "The SMIRNOFF section {tag:?} is not supported."
            )));
        }
        if !seen.insert(tag) {
            return Err(error(format!("Section {tag:?} appears twice.")));
        }
        let extra: &[&str] = match tag {
            "Author" | "Date" => &[],
            "Bonds" => &[
                "potential",
                "fractional_bondorder_method",
                "fractional_bondorder_interpolation",
            ],
            "Angles" => &["potential"],
            "ProperTorsions" => &[
                "potential",
                "default_idivf",
                "fractional_bondorder_method",
                "fractional_bondorder_interpolation",
            ],
            "ImproperTorsions" => &["potential", "default_idivf"],
            "vdW" => &[
                "method",
                "potential",
                "combining_rules",
                "scale12",
                "scale13",
                "scale14",
                "scale15",
                "cutoff",
                "switch_width",
                "periodic_method",
                "nonperiodic_method",
            ],
            "Electrostatics" => &[
                "method",
                "scale12",
                "scale13",
                "scale14",
                "scale15",
                "cutoff",
                "switch_width",
                "periodic_potential",
                "nonperiodic_potential",
                "exception_potential",
            ],
            "NAGLCharges" => &["model_file", "model_file_hash"],
            _ => &[],
        };
        let mut attrs = extra.to_vec();
        if !matches!(tag, "Author" | "Date") {
            attrs.push("version");
        }
        allowed_attributes(node, &attrs)?;
        if matches!(tag, "Electrostatics" | "NAGLCharges" | "Author" | "Date")
            && node.children().any(|n| n.is_element())
        {
            return Err(error(format!(
                "Section {tag:?} has an unexpected child element."
            )));
        }
    }
    Ok(())
}

/// The handler sections of one checked SMIRNOFF document.
struct Sections<'a, 'input> {
    bonds: Node<'a, 'input>,
    angles: Node<'a, 'input>,
    propers: Node<'a, 'input>,
    impropers: Option<Node<'a, 'input>>,
    constraints: Option<Node<'a, 'input>>,
    vdw: Node<'a, 'input>,
    electrostatics: Node<'a, 'input>,
    library: Option<Node<'a, 'input>>,
    nagl: Option<Node<'a, 'input>>,
    root: Node<'a, 'input>,
}

impl<'a, 'input> Sections<'a, 'input> {
    fn find(root: Node<'a, 'input>) -> Result<Self> {
        let optional = |name| {
            root.children()
                .find(|n: &Node<'_, '_>| n.has_tag_name(name))
        };
        let required =
            |name| optional(name).ok_or_else(|| error(format!("Section {name:?} is missing.")));
        Ok(Self {
            bonds: required("Bonds")?,
            angles: required("Angles")?,
            propers: required("ProperTorsions")?,
            impropers: optional("ImproperTorsions"),
            constraints: optional("Constraints"),
            vdw: required("vdW")?,
            electrostatics: required("Electrostatics")?,
            library: optional("LibraryCharges"),
            nagl: optional("NAGLCharges"),
            root,
        })
    }

    fn optional(&self, name: &str) -> Option<Node<'a, 'input>> {
        self.root.children().find(|n| n.has_tag_name(name))
    }

    /// The NAGL model identity declared by the NAGLCharges handler, if any.
    fn charge_model(&self) -> Result<Option<DeclaredChargeModel>> {
        self.nagl
            .map(|nagl| {
                require(nagl, "version", "0.3")?;
                DeclaredChargeModel::new(
                    attr(nagl, "model_file")?.to_owned(),
                    attr(nagl, "model_file_hash")?.to_owned(),
                )
                .ok_or_else(|| {
                    error(
                        "Section \"NAGLCharges\" lacks the attribute \"model_file\" or a \
                         64-digit SHA-256 \"model_file_hash\".",
                    )
                })
            })
            .transpose()
    }
}

/// Checks every handler's potential, divisor, version, and inert
/// fractional-bond-order declarations.
fn check_headers(sections: &Sections<'_, '_>) -> Result<()> {
    choice(
        sections.bonds,
        "potential",
        "harmonic",
        &["harmonic", "(k/2)*(r-length)^2"],
    )?;
    choice(sections.angles, "potential", "harmonic", &["harmonic"])?;
    for n in [Some(sections.propers), sections.impropers]
        .into_iter()
        .flatten()
    {
        choice(
            n,
            "potential",
            "k*(1+cos(periodicity*theta-phase))",
            &["k*(1+cos(periodicity*theta-phase))"],
        )?;
        let divisor = n.attribute("default_idivf").unwrap_or("auto");
        if divisor != "auto" && number(divisor)? <= 0.0 {
            return Err(error(format!(
                "The attribute \"default_idivf\" {divisor:?} of section {:?} is neither positive nor \"auto\".",
                n.tag_name().name()
            )));
        }
    }
    choice(
        sections.vdw,
        "potential",
        "Lennard-Jones-12-6",
        &["Lennard-Jones-12-6"],
    )?;
    choice(
        sections.vdw,
        "combining_rules",
        "Lorentz-Berthelot",
        &["Lorentz-Berthelot"],
    )?;
    for (name, versions) in [
        ("Bonds", &["0.3", "0.4"][..]),
        ("Angles", &["0.3"][..]),
        ("ProperTorsions", &["0.3", "0.4"][..]),
        ("ImproperTorsions", &["0.3"][..]),
        ("Constraints", &["0.3"][..]),
        ("vdW", &["0.3", "0.4"][..]),
        ("Electrostatics", &["0.3", "0.4"][..]),
        ("LibraryCharges", &["0.3"][..]),
    ] {
        if let Some(n) = sections.optional(name) {
            let version = attr(n, "version")?;
            choice(n, "version", version, versions)?;
        }
    }
    // These declarations are inert for fixed bond/torsion parameters. Actual
    // bond-order indexed attributes remain rejected by children().
    for n in [sections.bonds, sections.propers] {
        let default_method = if n.has_tag_name("Bonds") && attr(n, "version")? == "0.3" {
            "none"
        } else {
            "AM1-Wiberg"
        };
        choice(
            n,
            "fractional_bondorder_method",
            default_method,
            &["none", "AM1-Wiberg"],
        )?;
        choice(
            n,
            "fractional_bondorder_interpolation",
            "linear",
            &["linear"],
        )?;
    }
    Ok(())
}

/// Nonbonded settings with specification defaults, checked for support.
fn nonbonded_settings(
    vdw: Node<'_, '_>,
    electrostatics: Node<'_, '_>,
) -> Result<NonbondedSettings> {
    let (vdw_periodic_method, vdw_nonperiodic_method) = vdw_methods(vdw)?;
    let electrostatics_periodic_method = electrostatics_method(electrostatics)?;
    let settings = NonbondedSettings {
        vdw_cutoff: length_default(vdw, "cutoff", "9*angstrom")?,
        vdw_switch_width: length_default(vdw, "switch_width", "1*angstrom")?,
        electrostatics_cutoff: length_default(electrostatics, "cutoff", "9*angstrom")?,
        electrostatics_switch_width: length_default(electrostatics, "switch_width", "0*angstrom")?,
        vdw_scales: scales(vdw, "0.5")?,
        electrostatics_scales: scales(electrostatics, "0.833333")?,
        vdw_periodic_method,
        vdw_nonperiodic_method,
        electrostatics_periodic_method,
        electrostatics_nonperiodic_method: ElectrostaticsMethod::Coulomb,
    };
    if settings.vdw_scales[3] != 1.0 || settings.electrostatics_scales[3] != 1.0 {
        return Err(error("A \"scale15\" other than 1 is not supported."));
    }
    for (cutoff, width) in [
        (&settings.vdw_cutoff, &settings.vdw_switch_width),
        (
            &settings.electrostatics_cutoff,
            &settings.electrostatics_switch_width,
        ),
    ] {
        let (cutoff, width) = (cutoff.as_nm(), width.as_nm());
        if cutoff <= 0.0 {
            return Err(error(format!("The cutoff {cutoff} nm is not positive.")));
        }
        if width < 0.0 || width > cutoff {
            return Err(error(format!(
                "The switch width {width} nm is outside 0 to the cutoff {cutoff} nm."
            )));
        }
    }
    Ok(settings)
}

impl ForceField {
    /// Compiles bond, angle, and constraint rules.
    fn compile_valence(&mut self, sections: &Sections<'_, '_>) -> Result<()> {
        for n in children(sections.bonds, "Bond")? {
            let p = BondParameter {
                source: identity(n)?,
                length: Length::from_nm(quantity(n, "length", NM)?),
                k: quantity(n, "k", KJ_PER_MOL_NM2)?,
            };
            if p.length.as_nm() <= 0.0 || p.k < 0.0 {
                return Err(error(format!(
                    "{} has a nonpositive length or a negative force constant.",
                    subject(n)
                )));
            }
            self.bonds.push(rule(n, 2, p)?);
        }
        for n in children(sections.angles, "Angle")? {
            let p = AngleParameter {
                source: identity(n)?,
                angle: Angle::from_radians(quantity(n, "angle", RAD)?),
                k: quantity(n, "k", KJ_PER_MOL_RAD2)?,
            };
            if !(0.0..=std::f64::consts::PI).contains(&p.angle.as_radians()) || p.k < 0.0 {
                return Err(error(format!(
                    "{} has an angle outside 0 to \u{3c0} rad or a negative force constant.",
                    subject(n)
                )));
            }
            self.angles.push(rule(n, 3, p)?);
        }
        for n in optional_children(sections.constraints, "Constraint")? {
            let distance = n
                .attribute("distance")
                .map(|_| quantity(n, "distance", NM).map(Length::from_nm))
                .transpose()?;
            if distance.is_some_and(|x| x.as_nm() <= 0.0) {
                return Err(error(format!("{} has a nonpositive distance.", subject(n))));
            }
            self.constraints.push(rule(n, 2, (identity(n)?, distance))?);
        }
        Ok(())
    }

    /// Compiles proper and improper torsion rules.
    fn compile_torsions(&mut self, sections: &Sections<'_, '_>) -> Result<()> {
        for (section, improper) in [(Some(sections.propers), false), (sections.impropers, true)] {
            let Some(section) = section else { continue };
            let default = section.attribute("default_idivf").unwrap_or("auto");
            for n in children(section, if improper { "Improper" } else { "Proper" })? {
                let mut terms = Vec::new();
                for i in 1..=64 {
                    let name = format!("periodicity{i}");
                    if n.attribute(name.as_str()).is_none() {
                        break;
                    }
                    let value = attr(n, &name)?;
                    let periodicity = value.parse::<u32>().map_err(|e| {
                        invalid(
                            format!(
                                "The {name} {value:?} of {} is not a whole number.",
                                describe(n)
                            ),
                            e,
                        )
                    })?;
                    let divisor = n.attribute(format!("idivf{i}").as_str()).unwrap_or(default);
                    let idivf = if divisor == "auto" {
                        if improper {
                            3.0
                        } else {
                            0.0
                        }
                    } else {
                        number(divisor)?
                    };
                    if periodicity == 0 || idivf < 0.0 || (idivf == 0.0 && divisor != "auto") {
                        return Err(error(format!(
                            "{} has a zero periodicity{i} or an invalid idivf{i}.",
                            subject(n)
                        )));
                    }
                    let phase = Angle::from_radians(quantity(n, &format!("phase{i}"), RAD)?);
                    // The outer-atom orientation is immaterial only for phases
                    // that are integer multiples of pi. Rosemary uses pi.
                    let turns = phase.as_radians() / std::f64::consts::PI;
                    if improper && (turns - turns.round()).abs() > 1e-12 {
                        return Err(error(format!(
                            "The phase{i} of {} is not a multiple of \u{3c0}.",
                            describe(n)
                        )));
                    }
                    terms.push(TorsionTerm {
                        periodicity,
                        idivf,
                        phase,
                        k: MolarEnergy::from_kj_per_mol(quantity(n, &format!("k{i}"), KJ_PER_MOL)?),
                    });
                }
                if terms.is_empty() {
                    return Err(error(format!("{} has no torsion terms.", subject(n))));
                }
                let count = n
                    .attributes()
                    .filter(|a| a.name().starts_with("periodicity"))
                    .count();
                if count != terms.len() {
                    return Err(error(format!(
                        "{} skips a torsion term number.",
                        subject(n)
                    )));
                }
                for a in n.attributes() {
                    for prefix in ["phase", "k", "idivf"] {
                        if let Some(index) = a
                            .name()
                            .strip_prefix(prefix)
                            .and_then(|s| s.parse::<usize>().ok())
                        {
                            if index == 0 || index > terms.len() {
                                return Err(error(format!(
                                    "{} has {:?} without a matching periodicity.",
                                    subject(n),
                                    a.name()
                                )));
                            }
                        }
                    }
                }
                let p = rule(
                    n,
                    4,
                    TorsionParameter {
                        source: identity(n)?,
                        terms,
                    },
                )?;
                if improper {
                    self.impropers.push(p);
                } else {
                    self.propers.push(p);
                }
            }
        }
        Ok(())
    }

    /// Compiles vdW and library charge rules.
    fn compile_nonbonded(&mut self, sections: &Sections<'_, '_>) -> Result<()> {
        for n in children(sections.vdw, "Atom")? {
            let sigma = match (n.attribute("sigma"), n.attribute("rmin_half")) {
                (Some(_), None) => Length::from_nm(quantity(n, "sigma", NM)?),
                (None, Some(_)) => {
                    Length::from_nm(quantity(n, "rmin_half", NM)? * 2.0 / 2f64.powf(1.0 / 6.0))
                }
                _ => {
                    return Err(error(format!(
                        "{} needs exactly one of sigma and rmin_half.",
                        subject(n)
                    )))
                }
            };
            let epsilon = MolarEnergy::from_kj_per_mol(quantity(n, "epsilon", KJ_PER_MOL)?);
            if sigma.as_nm() <= 0.0 || epsilon.as_kj_per_mol() < 0.0 {
                return Err(error(format!(
                    "{} has a nonpositive sigma or a negative epsilon.",
                    subject(n)
                )));
            }
            self.vdw.push(rule(
                n,
                1,
                VdwParameter {
                    source: identity(n)?,
                    sigma,
                    epsilon,
                },
            )?);
        }
        for n in optional_children(sections.library, "LibraryCharge")? {
            let query = smirks(n)?;
            let size = TaggedQuery::new(&query)
                .map_err(|e| {
                    invalid(
                        format!("Cannot tag the SMIRKS pattern of {}.", describe(n)),
                        e,
                    )
                })?
                .tags()
                .len();
            if size == 0
                || n.attributes()
                    .filter(|a| a.name().starts_with("charge"))
                    .count()
                    != size
            {
                return Err(error(format!(
                    "{} does not have one charge per tagged atom.",
                    subject(n)
                )));
            }
            let charges = (1..=size)
                .map(|i| quantity(n, &format!("charge{i}"), E_CHARGE))
                .collect::<Result<Vec<_>>>()?;
            self.library.push(rule(
                n,
                size,
                LibraryCharge {
                    source: identity(n)?,
                    charges,
                },
            )?);
        }
        Ok(())
    }
}

fn compatible_settings(a: &NonbondedSettings, b: &NonbondedSettings) -> bool {
    let length = |x: &Length, y: &Length| {
        let (x, y) = (x.as_nm(), y.as_nm());
        (x - y).abs() <= 8.0 * f64::EPSILON * x.abs().max(y.abs())
    };
    length(&a.vdw_cutoff, &b.vdw_cutoff)
        && length(&a.vdw_switch_width, &b.vdw_switch_width)
        && length(&a.electrostatics_cutoff, &b.electrostatics_cutoff)
        && length(
            &a.electrostatics_switch_width,
            &b.electrostatics_switch_width,
        )
        && a.vdw_scales == b.vdw_scales
        && a.electrostatics_scales == b.electrostatics_scales
        && a.vdw_periodic_method == b.vdw_periodic_method
        && a.vdw_nonperiodic_method == b.vdw_nonperiodic_method
        && a.electrostatics_periodic_method == b.electrostatics_periodic_method
        && a.electrostatics_nonperiodic_method == b.electrostatics_nonperiodic_method
}

fn optional_children<'a, 'input>(
    node: Option<Node<'a, 'input>>,
    name: &str,
) -> Result<Vec<Node<'a, 'input>>> {
    node.map(|n| children(n, name))
        .transpose()
        .map(Option::unwrap_or_default)
}

fn vdw_methods(node: Node<'_, '_>) -> Result<(VdwMethod, VdwMethod)> {
    let method = |name| match name {
        "cutoff" => VdwMethod::Cutoff,
        _ => VdwMethod::NoCutoff,
    };
    if attr(node, "version")? == "0.3" {
        absent(node, &["periodic_method", "nonperiodic_method"])?;
        choice(node, "method", "cutoff", &["cutoff"])?;
        Ok((VdwMethod::Cutoff, VdwMethod::NoCutoff))
    } else {
        absent(node, &["method"])?;
        Ok((
            method(choice(
                node,
                "periodic_method",
                "cutoff",
                &["cutoff", "no-cutoff"],
            )?),
            method(choice(
                node,
                "nonperiodic_method",
                "no-cutoff",
                &["cutoff", "no-cutoff"],
            )?),
        ))
    }
}

fn electrostatics_method(node: Node<'_, '_>) -> Result<ElectrostaticsMethod> {
    if attr(node, "version")? == "0.3" {
        absent(
            node,
            &[
                "periodic_potential",
                "nonperiodic_potential",
                "exception_potential",
            ],
        )?;
        Ok(match choice(node, "method", "PME", &["PME", "Coulomb"])? {
            "PME" => ElectrostaticsMethod::Ewald3DConductingBoundary,
            _ => ElectrostaticsMethod::Coulomb,
        })
    } else {
        absent(node, &["method"])?;
        choice(node, "nonperiodic_potential", "Coulomb", &["Coulomb"])?;
        choice(node, "exception_potential", "Coulomb", &["Coulomb"])?;
        Ok(
            match choice(
                node,
                "periodic_potential",
                "Ewald3D-ConductingBoundary",
                &["Ewald3D-ConductingBoundary", "PME", "Coulomb"],
            )? {
                "Coulomb" => ElectrostaticsMethod::Coulomb,
                _ => ElectrostaticsMethod::Ewald3DConductingBoundary,
            },
        )
    }
}

fn absent(node: Node<'_, '_>, names: &[&str]) -> Result<()> {
    for name in names {
        if node.attribute(*name).is_some() {
            return Err(error(format!(
                "Attribute {name:?} is not valid in section {:?} version {}.",
                node.tag_name().name(),
                attr(node, "version")?
            )));
        }
    }
    Ok(())
}

fn choice<'a>(
    node: Node<'a, '_>,
    name: &str,
    default: &'a str,
    supported: &[&str],
) -> Result<&'a str> {
    let value = node.attribute(name).unwrap_or(default);
    if supported.contains(&value) {
        Ok(value)
    } else {
        Err(error(format!(
            "The {name} {value:?} of section {:?} is not supported. Supported values are {}.",
            node.tag_name().name(),
            supported
                .iter()
                .map(|value| format!("{value:?}"))
                .collect::<Vec<_>>()
                .join(", ")
        )))
    }
}

fn children<'a, 'input>(node: Node<'a, 'input>, name: &str) -> Result<Vec<Node<'a, 'input>>> {
    node.children()
        .filter(Node::is_element)
        .map(|n| {
            if !n.has_tag_name(name) || n.tag_name().namespace().is_some() {
                return Err(error(format!(
                    "Section {:?} has an unexpected element {:?}.",
                    node.tag_name().name(),
                    n.tag_name().name()
                )));
            }
            if n.children().any(|child| child.is_element()) {
                return Err(error(format!("{} has a child element.", subject(n))));
            }
            if n.attributes().any(|a| a.name().contains("bondorder")) {
                return Err(error(format!(
                    "{} uses fractional bond order interpolation. It is not supported.",
                    subject(n)
                )));
            }
            for a in n.attributes() {
                let key = a.name();
                let common = matches!(key, "id" | "smirks" | "parent_id" | "description" | "name");
                let indexed = |prefix: &str| {
                    key.strip_prefix(prefix)
                        .is_some_and(|s| !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()))
                };
                let supported = match name {
                    "Bond" => matches!(key, "length" | "k"),
                    "Angle" => matches!(key, "angle" | "k"),
                    "Proper" | "Improper" => ["periodicity", "phase", "k", "idivf"]
                        .iter()
                        .any(|p| indexed(p)),
                    "Atom" => matches!(key, "sigma" | "rmin_half" | "epsilon"),
                    "Constraint" => key == "distance",
                    "LibraryCharge" => indexed("charge"),
                    _ => false,
                };
                if a.namespace().is_some() || (!common && !supported) {
                    return Err(error(format!(
                        "{} has the unsupported attribute {key:?}.",
                        subject(n)
                    )));
                }
            }
            Ok(n)
        })
        .collect()
}
fn attr<'a>(n: Node<'a, '_>, key: &str) -> Result<&'a str> {
    n.attribute(key)
        .ok_or_else(|| error(format!("{} has no {key:?} attribute.", subject(n))))
}
fn allowed_attributes(node: Node<'_, '_>, allowed: &[&str]) -> Result<()> {
    if node.tag_name().namespace().is_some() {
        return Err(error(format!(
            "{} has an XML namespace. Namespaces are not supported.",
            subject(node)
        )));
    }
    for a in node.attributes() {
        if a.namespace().is_some() || !allowed.contains(&a.name()) {
            return Err(error(format!(
                "{} has the unsupported attribute {:?}.",
                subject(node),
                a.name()
            )));
        }
    }
    Ok(())
}
fn require(n: Node<'_, '_>, key: &str, expected: &str) -> Result<()> {
    if attr(n, key)? == expected {
        Ok(())
    } else {
        Err(error(format!(
            "{} has {key} {:?}. Only {expected:?} is supported.",
            subject(n),
            attr(n, key)?
        )))
    }
}
fn identity(n: Node<'_, '_>) -> Result<ParameterIdentity> {
    Ok(ParameterIdentity {
        id: n.attribute("id").unwrap_or("").into(),
        smirks: attr(n, "smirks")?.into(),
    })
}
fn rule<P>(n: Node<'_, '_>, size: usize, parameter: P) -> Result<Rule<P>> {
    let query = smirks(n)?;
    let tagged = TaggedQuery::new(&query).map_err(|e| {
        invalid(
            format!("Cannot tag the SMIRKS pattern of {}.", describe(n)),
            e,
        )
    })?;
    if tagged.tags().iter().map(|(t, _)| *t).ne(1..=size as u32) {
        return Err(error(format!(
            "The SMIRKS pattern of {} does not tag atoms 1 to {size}.",
            describe(n)
        )));
    }
    Ok(Rule { query, parameter })
}
fn smirks(n: Node<'_, '_>) -> Result<QueryGraph> {
    smarts::parse_str(attr(n, "smirks")?, Default::default()).map_err(|e| {
        invalid(
            format!("Cannot parse the SMIRKS pattern of {}.", describe(n)),
            e,
        )
    })
}
fn number(s: &str) -> Result<f64> {
    let x = s
        .parse::<f64>()
        .map_err(|e| invalid(format!("The value {s:?} is not a number."), e))?;
    if x.is_finite() {
        Ok(x)
    } else {
        Err(error(format!("The value {s:?} is not finite.")))
    }
}
fn scales(n: Node<'_, '_>, scale14: &str) -> Result<[f64; 4]> {
    let mut values = [0.0; 4];
    for (i, x) in values.iter_mut().enumerate() {
        *x = number(
            n.attribute(format!("scale1{}", i + 2).as_str())
                .unwrap_or(["0", "0", scale14, "1"][i]),
        )?;
        if !(0.0..=1.0).contains(x) {
            return Err(error(format!(
                "The scale1{} {x} of section {:?} is outside 0 to 1.",
                i + 2,
                n.tag_name().name()
            )));
        }
    }
    Ok(values)
}
/// The value of attribute `key` in `target`.
fn quantity(n: Node<'_, '_>, key: &str, target: UnitScale) -> Result<f64> {
    quantity_default(n, key, attr(n, key)?, target)
}
/// The length of attribute `key`, or of `default` without one.
fn length_default(n: Node<'_, '_>, key: &str, default: &str) -> Result<Length> {
    quantity_default(n, key, default, NM).map(Length::from_nm)
}
/// The value of attribute `key`, or of `default` without one, in `target`.
fn quantity_default(n: Node<'_, '_>, key: &str, default: &str, target: UnitScale) -> Result<f64> {
    parse_quantity(n.attribute(key).unwrap_or(default), target).map_err(|e| {
        ForceFieldError::caused(
            ForceFieldErrorKind::ForceField,
            format!("The {key} of {} is invalid.", describe(n)),
            e,
        )
    })
}

#[cfg(test)]
mod tests;
