use super::*;

#[test]
fn ranges_cover_every_index_once_in_order() {
    for threads in 1..=9 {
        for len in [0, 1, 7, 64, 1000] {
            let ranges = ranges(threads, len, 4);
            assert!(ranges.len() <= threads);
            assert!(ranges
                .iter()
                .all(|range| range.len() >= 4 || ranges.len() == 1));
            let indices = ranges.into_iter().flatten().collect::<Vec<_>>();
            assert_eq!(indices, (0..len).collect::<Vec<_>>());
        }
    }
}

#[test]
fn weighted_ranges_cover_every_index_once_and_share_the_weight() {
    let skewed = (0..60)
        .map(|index| if index < 10 { 50 } else { 1 })
        .collect::<Vec<_>>();
    for threads in 1..=9 {
        for weights in [vec![], vec![0; 5], vec![7], vec![1; 100], skewed.clone()] {
            let ranges = weighted_ranges(threads, &weights);
            assert!(ranges.len() <= threads.max(1));
            let indices = ranges.iter().cloned().flatten().collect::<Vec<_>>();
            assert_eq!(indices, (0..weights.len()).collect::<Vec<_>>());
        }
        let ranges = weighted_ranges(threads, &skewed);
        let total = skewed.iter().sum::<usize>();
        let heaviest = skewed.iter().max().unwrap();
        for range in ranges {
            let weight = skewed[range].iter().sum::<usize>();
            assert!(
                weight <= total / threads + heaviest,
                "{threads} threads: {weight}"
            );
        }
    }
}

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
