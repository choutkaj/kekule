//! The tautomer transforms.
//!
//! Names, patterns, bond orders and charge changes are those of RDKit
//! 2026.03.3 (`TautomerCatalog/tautomerTransforms.in`, Copyright (C) 2021
//! Greg Landrum), which derives them from Sitzmann, Ihlenfeldt and Nicklaus,
//! J. Comput.-Aided Mol. Des. 24, 521 (2010); BSD 3-Clause, see LICENSE-RDKit.
//! Ranges such as `z{1-2}` are written out as alternatives.
use std::sync::OnceLock;

use super::pattern::Pattern;
use crate::molecule::BondOrder;

/// A prototropic transform: the movement of one hydrogen along a path of
/// alternating bonds.
///
/// The names are those of RDKit's transform set, where `f` and `r` are the
/// forward and reverse direction of one equilibrium.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum TautomerTransform {
    /// A carbonyl or thiocarbonyl compound to its enol.
    KetoEnol,
    /// An enol to its carbonyl or thiocarbonyl compound.
    EnolKeto,
    /// A vinylogous carbonyl compound to its dienol.
    KetoEnol15,
    /// A dienol to its vinylogous carbonyl compound.
    EnolKeto15,
    /// An imine to its enamine.
    ImineEnamine,
    /// An enamine to its imine.
    EnamineImine,
    /// An amine next to an exocyclic double bond to its imine.
    SpecialImineForward,
    /// An alkyl group next to an aromatic nitrogen to its alkylidene.
    SpecialImineReverse,
    /// As [`Self::SpecialImineReverse`], for the other Kekulé form of a
    /// six-membered ring.
    SpecialImineReverseAlternate,
    /// A 1,3 shift from nitrogen at a ring atom, as in lactam and lactim.
    HeteroatomShift13FromNitrogen,
    /// A 1,3 shift to nitrogen at a ring atom.
    HeteroatomShift13ToNitrogen,
    /// A 1,3 shift between any two heteroatoms, as in amides, amidines,
    /// guanidines and ureas.
    HeteroatomShift13,
    /// A 1,5 shift between two heteroatoms over a carbon–carbon bond.
    HeteroatomShift15,
    /// A 1,5 shift between two heteroatoms, over aromatic nitrogens too.
    HeteroatomShift15Forward,
    /// As [`Self::HeteroatomShift15Forward`], in reverse.
    HeteroatomShift15Reverse,
    /// A 1,7 shift between two heteroatoms or to carbon.
    HeteroatomShift17Forward,
    /// A 1,7 shift between two heteroatoms or from carbon.
    HeteroatomShift17Reverse,
    /// A 1,9 shift between two heteroatoms.
    HeteroatomShift19,
    /// A 1,11 shift between two heteroatoms.
    HeteroatomShift111,
    /// A hydroxyfuran, or its sulfur or nitrogen analogue, to its furanone.
    HydroxyfuranFuranone,
    /// A furanone to its hydroxyfuran.
    FuranoneHydroxyfuran,
    /// A ketene to its ynol.
    KeteneYnol,
    /// An ynol to its ketene.
    YnolKetene,
    /// A nitro compound to its aci-nitro form.
    NitroAciNitro,
    /// An aci-nitro compound to its nitro form.
    AciNitroNitro,
    /// An oxime to its nitroso compound.
    OximeNitroso,
    /// A nitroso compound to its oxime.
    NitrosoOxime,
    /// A quinone oxime to its nitrosophenol.
    QuinoneOximeNitrosophenol,
    /// A nitrosophenol to its quinone oxime.
    NitrosophenolQuinoneOxime,
    /// Cyanic acid to isocyanic acid.
    CyanicIsocyanic,
    /// Isocyanic acid to cyanic acid.
    IsocyanicCyanic,
    /// Formamidinesulfinic acid to its sulfinyl form.
    FormamidinesulfinicForward,
    /// The sulfinyl form to formamidinesulfinic acid.
    FormamidinesulfinicReverse,
    /// Hydrogen cyanide to hydrogen isocyanide.
    CyanideIsocyanide,
    /// Hydrogen isocyanide to hydrogen cyanide.
    IsocyanideCyanide,
    /// A phosphite to its phosphonate.
    PhosphitePhosphonate,
    /// A phosphonate to its phosphite.
    PhosphonatePhosphite,
}

named_enum! {
    /// The transform's name in RDKit's set, with the two unnamed variants told
    /// apart.
    TautomerTransform, "tautomer transform", {
        KetoEnol => "1,3 (thio)keto/enol f",
        EnolKeto => "1,3 (thio)keto/enol r",
        KetoEnol15 => "1,5 (thio)keto/enol f",
        EnolKeto15 => "1,5 (thio)keto/enol r",
        ImineEnamine => "aliphatic imine f",
        EnamineImine => "aliphatic imine r",
        SpecialImineForward => "special imine f",
        SpecialImineReverse => "special imine r",
        SpecialImineReverseAlternate => "special imine r2",
        HeteroatomShift13FromNitrogen => "1,3 aromatic heteroatom H shift f",
        HeteroatomShift13ToNitrogen => "1,3 aromatic heteroatom H shift r",
        HeteroatomShift13 => "1,3 heteroatom H shift",
        HeteroatomShift15 => "1,5 aromatic heteroatom H shift",
        HeteroatomShift15Forward => "1,5 aromatic heteroatom H shift f",
        HeteroatomShift15Reverse => "1,5 aromatic heteroatom H shift r",
        HeteroatomShift17Forward => "1,7 aromatic heteroatom H shift f",
        HeteroatomShift17Reverse => "1,7 aromatic heteroatom H shift r",
        HeteroatomShift19 => "1,9 aromatic heteroatom H shift f",
        HeteroatomShift111 => "1,11 aromatic heteroatom H shift f",
        HydroxyfuranFuranone => "furanone f",
        FuranoneHydroxyfuran => "furanone r",
        KeteneYnol => "keten/ynol f",
        YnolKetene => "keten/ynol r",
        NitroAciNitro => "ionic nitro/aci-nitro f",
        AciNitroNitro => "ionic nitro/aci-nitro r",
        OximeNitroso => "oxim/nitroso f",
        NitrosoOxime => "oxim/nitroso r",
        QuinoneOximeNitrosophenol => "oxim/nitroso via phenol f",
        NitrosophenolQuinoneOxime => "oxim/nitroso via phenol r",
        CyanicIsocyanic => "cyano/iso-cyanic acid f",
        IsocyanicCyanic => "cyano/iso-cyanic acid r",
        FormamidinesulfinicForward => "formamidinesulfinic acid f",
        FormamidinesulfinicReverse => "formamidinesulfinic acid r",
        CyanideIsocyanide => "isocyanide f",
        IsocyanideCyanide => "isocyanide r",
        PhosphitePhosphonate => "phosphonic acid f",
        PhosphonatePhosphite => "phosphonic acid r",
    }
}

impl TautomerTransform {
    /// The transform's pattern. The hydrogen leaves its first atom and joins
    /// its last; bonds are localized, so `-` and `=` match the bonds of a
    /// Kekulé form of an aromatic ring.
    pub const fn smarts(self) -> &'static str {
        match self {
            Self::KetoEnol => "[CX4!H0;R0,R1,R2]-[C;z1,z2]=[O,S,Se,Te;X1]",
            Self::EnolKeto => "[O,S,Se,Te;X2!H0]-[#6;z1,z2]=[C,cz0R0,cz0R1,cz1R0,cz1R1]",
            Self::KetoEnol15 => "[CX4z0,NX3;!H0]-[C]=[C][Cz1H0]=[O,S,Se,Te;X1]",
            Self::EnolKeto15 => "[O,S,Se,Te;X2!H0]-[Cz1H0]=[C]-[C]=[Cz0,N]",
            Self::ImineEnamine => "[CX4!H0;R0,R1,R2]-[Cz1]=[NX2;N!H0,$(N-a)]",
            Self::EnamineImine => "[NX3;NH2,$([NH1]-a)]-[C;z1,z2]=[CX3]",
            Self::SpecialImineForward => "[Nz0!H0]-[C]=[Cz0X3R0]",
            Self::SpecialImineReverse => "[Cz0R0X4!H0]-[c]=[nz0]",
            Self::SpecialImineReverseAlternate => "[Cz0R0X4!H0]-[cr6](=[cr6])-[nr6H0z0]",
            Self::HeteroatomShift13FromNitrogen => "[#7+0!H0]-[#6R1]=[O,#7X2+0]",
            Self::HeteroatomShift13ToNitrogen => "[O,#7+0;!H0]-[#6R1]=[#7+0X2]",
            Self::HeteroatomShift13 => {
                "[#7+0,S,O,Se,Te;!H0]-[#7X2,#6,#15X3H0]=[#7+0,#16,#8,Se,Te]"
            }
            Self::HeteroatomShift15 => {
                "[#7+0,#16,#8;!H0]-[#6,#7]=[#6]-[#6,#7]=[#7+0,#16,#8;H0]"
            }
            Self::HeteroatomShift15Forward => {
                "[#7+0,#16,#8,Se,Te;!H0]-[#6,nX2]=[#6,nX2]-[#6,#7X2]=[#7X2+0,S,O,Se,Te]"
            }
            Self::HeteroatomShift15Reverse => {
                "[#7+0,S,O,Se,Te;!H0]-[#6,#7X2]=[#6,nX2]-[#6,nX2]=[#7+0,#16,#8,Se,Te]"
            }
            Self::HeteroatomShift17Forward => {
                "[#7+0,#8,#16,Se,Te;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6]-[#6,#7X2]=[#7X2+0,S,O,Se,Te,Cz0X3]"
            }
            Self::HeteroatomShift17Reverse => {
                "[#7+0,S,O,Se,Te,Cz0X4;!H0]-[#6,#7X2]=[#6]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[NX2,S,O,Se,Te]"
            }
            Self::HeteroatomShift19 => {
                "[#7+0,O;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#7+0,O]"
            }
            Self::HeteroatomShift111 => {
                "[#7+0,O;!H0]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#7X2+0,O]"
            }
            Self::HydroxyfuranFuranone => {
                "[O,S,N;!H0]-[#6z2r5]=,:[#6X3r5;$([#6]([#6;r5])=,:[#6X3r5])]"
            }
            Self::FuranoneHydroxyfuran => "[#6r5!H0;$([#6]([#6r5])[#6r5])][#6z2r5]=[O,S,N]",
            Self::KeteneYnol => "[C!H0]=[C]=[O,S,Se,Te;X1]",
            Self::YnolKetene => "[O,S,Se,Te;!H0X2]-[C]#[C]",
            Self::NitroAciNitro => "[C!H0]-[N+;$([N][O-])]=[O]",
            Self::AciNitroNitro => "[O!H0]-[N+;$([N][O-])]=[C]",
            Self::OximeNitroso => "[O!H0]-[Nz1]=[C]",
            Self::NitrosoOxime => "[C!H0]-[Nz1]=[O]",
            Self::QuinoneOximeNitrosophenol => "[O!H0]-[N]=[C]-[C]=[C]-[C]=[OH0]",
            Self::NitrosophenolQuinoneOxime => "[O!H0]-[c]=,:[c][c]=,:[c]-[N]=[OH0]",
            Self::CyanicIsocyanic => "[O!H0]-[C]#[N]",
            Self::IsocyanicCyanic => "[N!H0]=[C]=[O]",
            Self::FormamidinesulfinicForward => "[O,N;!H0]-[C]=[S,Se,Te;v6]=[O]",
            Self::FormamidinesulfinicReverse => "[O!H0]-[S,Se,Te;v4]-[C]=[O,N]",
            Self::CyanideIsocyanide => "[C+0!H0]#[N+0]",
            Self::IsocyanideCyanide => "[N+!H0]#[C-]",
            Self::PhosphitePhosphonate => "[OH]-[PX3H0]",
            Self::PhosphonatePhosphite => "[PX4H]=[O]",
        }
    }

    /// The orders the path's bonds take, or `None` where each single bond
    /// becomes double and each double bond single.
    const fn product_orders(self) -> Option<&'static [BondOrder]> {
        use BondOrder::{Double, Single, Triple};
        match self {
            Self::SpecialImineReverseAlternate => Some(&[Double, Double, Single]),
            Self::KeteneYnol | Self::IsocyanicCyanic => Some(&[Triple, Single]),
            Self::YnolKetene | Self::CyanicIsocyanic => Some(&[Double, Double]),
            Self::FormamidinesulfinicForward => Some(&[Double, Single, Single]),
            Self::FormamidinesulfinicReverse => Some(&[Double, Double, Single]),
            Self::CyanideIsocyanide | Self::IsocyanideCyanide => Some(&[Triple]),
            Self::PhosphitePhosphonate => Some(&[Double]),
            Self::PhosphonatePhosphite => Some(&[Single]),
            _ => None,
        }
    }

    /// The change of formal charge of every atom of the path.
    const fn charge_changes(self) -> &'static [i8] {
        match self {
            Self::CyanideIsocyanide | Self::IsocyanideCyanide => &[-1, 1],
            _ => &[],
        }
    }
}

/// A transform ready to match and apply.
#[derive(Debug)]
pub(super) struct CompiledTransform {
    pub(super) transform: TautomerTransform,
    pub(super) pattern: Pattern,
    /// The order of each bond of the pattern before the transform.
    pub(super) orders: Vec<BondOrder>,
    /// The order of each bond after it, or `None` as
    /// [`TautomerTransform::product_orders`].
    pub(super) product_orders: Option<&'static [BondOrder]>,
    pub(super) charge_changes: &'static [i8],
}

impl CompiledTransform {
    /// The order the bond at `index` of the pattern takes when it had
    /// `order`.
    pub(super) fn product_order(&self, index: usize, order: BondOrder) -> BondOrder {
        match self.product_orders {
            Some(orders) => orders[index],
            None => match order {
                BondOrder::Single => BondOrder::Double,
                BondOrder::Double => BondOrder::Single,
                other => other,
            },
        }
    }
}

/// Every transform, in the order they are tried.
pub(super) fn compiled() -> &'static [CompiledTransform] {
    static COMPILED: OnceLock<Vec<CompiledTransform>> = OnceLock::new();
    COMPILED.get_or_init(|| {
        TautomerTransform::ALL
            .into_iter()
            .map(|transform| {
                let pattern = Pattern::compile(transform.smarts());
                CompiledTransform {
                    transform,
                    orders: pattern.orders(),
                    pattern,
                    product_orders: transform.product_orders(),
                    charge_changes: transform.charge_changes(),
                }
            })
            .collect()
    })
}
