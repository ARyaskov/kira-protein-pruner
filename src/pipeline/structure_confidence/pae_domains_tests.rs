use super::*;

fn pae_block_diagonal(n: usize, block: usize, intra: f32, inter: f32) -> PAE {
    let mut values = vec![inter; n * n];
    for i in 0..n {
        for j in 0..n {
            let same_block = (i / block) == (j / block);
            values[i * n + j] = if same_block { intra } else { inter };
        }
    }
    PAE { n, values }
}

#[test]
fn single_domain_when_all_low() {
    let pae = pae_block_diagonal(60, 60, 2.0, 2.0);
    let cfg = PaeDomainConfig {
        enable: true,
        ..PaeDomainConfig::default()
    };
    let r = compute_pae_domains(&pae, &cfg);
    assert_eq!(r.domain_count, 1, "got domains: {:?}", r.domains);
}

#[test]
fn two_domains_when_block_diagonal() {
    let pae = pae_block_diagonal(60, 30, 2.0, 20.0);
    let cfg = PaeDomainConfig {
        enable: true,
        ..PaeDomainConfig::default()
    };
    let r = compute_pae_domains(&pae, &cfg);
    assert_eq!(
        r.domain_count, 2,
        "expected 2 domains, got {:?}",
        r.domains
    );
}

#[test]
fn expected_mismatch_rejects() {
    let pae = pae_block_diagonal(60, 30, 2.0, 20.0);
    let cfg = PaeDomainConfig {
        enable: true,
        expected_domain_count: Some(1),
        ..PaeDomainConfig::default()
    };
    let r = compute_pae_domains(&pae, &cfg);
    assert!(!r.passes_thresholds);
    assert_eq!(r.matches_expected, Some(false));
}

#[test]
fn expected_match_passes() {
    let pae = pae_block_diagonal(60, 30, 2.0, 20.0);
    let cfg = PaeDomainConfig {
        enable: true,
        expected_domain_count: Some(2),
        ..PaeDomainConfig::default()
    };
    let r = compute_pae_domains(&pae, &cfg);
    assert!(r.passes_thresholds);
    assert_eq!(r.matches_expected, Some(true));
}
