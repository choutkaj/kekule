use super::AlpbSolvent;

#[test]
fn solvents_are_found_by_identifier_name_or_xtb_name() {
    assert_eq!(AlpbSolvent::all().len(), 25);
    for solvent in AlpbSolvent::all() {
        assert_eq!(AlpbSolvent::find(solvent.id()), Some(solvent));
        assert_eq!(AlpbSolvent::find(solvent.name()), Some(solvent));
        for name in solvent.xtb_names() {
            assert_eq!(AlpbSolvent::find(name), Some(solvent), "{name}");
        }
        assert!(solvent.dielectric() >= 1.0);
    }
    for (name, id) in [
        ("H2O", "water"),
        (" octanol(wet) ", "octanol_wet"),
        ("CS2", "carbon_disulfide"),
        ("furane", "furan"),
        ("Diethyl Ether", "ether"),
        ("n-hexane", "hexane"),
    ] {
        assert_eq!(AlpbSolvent::find(name).map(AlpbSolvent::id), Some(id));
    }
    for name in ["", "wet octanol", "octanol_dry", "ammonia"] {
        assert!(AlpbSolvent::find(name).is_none(), "{name}");
    }
    let water = AlpbSolvent::water();
    assert_eq!((water.id(), water.dielectric()), ("water", 78.5));
}

#[test]
fn no_name_belongs_to_two_solvents() {
    let mut names: Vec<String> = AlpbSolvent::all()
        .iter()
        .flat_map(|s| {
            let own = [s.id(), s.name()];
            let mut names: Vec<_> = own
                .into_iter()
                .chain(s.xtb_names().iter().copied())
                .collect();
            names.sort_unstable();
            names.dedup();
            names
        })
        .map(str::to_ascii_lowercase)
        .collect();
    let count = names.len();
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), count);
}
