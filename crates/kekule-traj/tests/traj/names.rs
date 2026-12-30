//! The stable text names of the trajectory formats, which `Display` writes
//! and `FromStr` reads back, as kekule names its own enums.

use kekule_traj::TrajectoryFormat;

#[test]
fn format_names_are_stable_and_read_back() {
    let names = TrajectoryFormat::ALL.map(TrajectoryFormat::name);
    assert_eq!(names, ["XYZ", "DCD", "XTC", "TRR"]);
    for format in TrajectoryFormat::ALL {
        let text = format.name();
        assert_eq!(format.to_string(), text);
        assert_eq!(text.parse(), Ok(format));
        for other in [format!(" {text}"), format!("{text}x"), text.repeat(2)] {
            let error = other.parse::<TrajectoryFormat>().unwrap_err();
            assert_eq!(error.name(), other);
            assert_eq!(
                error.to_string(),
                format!("There is no trajectory format {other:?}.")
            );
        }
    }
    assert!("".parse::<TrajectoryFormat>().is_err());
}
