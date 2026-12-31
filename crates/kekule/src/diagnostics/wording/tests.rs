use super::*;
use crate::diagnostics::{LimitExceeded, Resource};

#[test]
fn limits_describe_their_counts() {
    assert_eq!(
        LimitExceeded::first_beyond(Resource::Rows, 0)
            .describe()
            .to_string(),
        "row limit: 1 row of 0"
    );
    assert_eq!(
        LimitExceeded::first_beyond(Resource::MatrixEntries, 0)
            .describe()
            .to_string(),
        "matrix entry limit: 1 entry of 0"
    );
}

#[test]
fn counts_group_thousands() {
    for (count, text) in [
        (0, "0"),
        (999, "999"),
        (1_000, "1,000"),
        (12_345, "12,345"),
        (123_456, "123,456"),
        (1_234_567, "1,234,567"),
    ] {
        assert_eq!(Count(count).to_string(), text);
    }
}
