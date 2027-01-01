//! Parallel maps: results come back in item order on every pool.

use kekule_core::par::{map, map_ranges, map_weighted_ranges};

#[test]
fn maps_return_results_in_order_on_every_pool() {
    for threads in [1, 2, 5] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            assert_eq!(
                map(100, |index| index * 3),
                (0..100).map(|index| index * 3).collect::<Vec<_>>()
            );
            let chunks = map_ranges(1000, 16, |range| range.collect::<Vec<_>>());
            assert_eq!(chunks.concat(), (0..1000).collect::<Vec<_>>());
            let chunks = map_weighted_ranges(&[3; 40], |range| range.collect::<Vec<_>>());
            assert_eq!(chunks.concat(), (0..40).collect::<Vec<_>>());
        });
    }
}
