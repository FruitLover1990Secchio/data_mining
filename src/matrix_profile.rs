
pub fn matrix_profile(ts: Vec<i32>, window_length: usize) -> (Vec<f64>, Vec<usize>) {
    let mut profile = vec![f64::INFINITY; ts.len() - window_length + 1];
    let mut index = vec![0; ts.len() - window_length + 1];
    let motifs = motifs_generation(ts, window_length);

    for i in 0..motifs.len() { // First loop over all motifs
        for k in 0..(motifs.len() - i) { // Each motif compare against others
            if (i as i32 - k as i32).abs() < (window_length / 4) as i32 {
                continue;
            }

            let dist = euclidean_distance(&motifs[i], &motifs[k]);
            if dist < profile[k] {  //check both sides of the matrix
                profile[k] = dist;
            }
            if dist < profile[i] {
                profile[i] = dist;
            }
        }

    }
    (profile, index)
}

fn motifs_generation(ts:Vec<i32>, window_length: usize) -> Vec<Vec<f64>> {
    let mut motifs:Vec<Vec<f64>> = Vec::new();

    //remember to check that win_len < ts.len()
    for i in 0..=(ts.len() - window_length)  {
        motifs.push(
            z_normalize(&ts[i..i+window_length])
        );
    }
    motifs
}


// breaks with sliding windows of length 0 and 1, not an issue for my usage
fn z_normalize(window: &[i32]) -> Vec<f64> {
    let mut z_norm:Vec<f64> = window.iter().map(|&x| x as f64).collect();
    let mut mean = 0.0_f64;
    for z in &z_norm {
        mean += *z;
    }
    mean = mean / (z_norm.len() as f64);

    let mut std_dev = 0.0_f64;
    for z in &z_norm {
        std_dev += (*z - mean).powf(2.0); 
    }

    std_dev = (std_dev / (z_norm.len() - 1) as f64).sqrt();

    if std_dev <= 1e-10 {
        vec![0.0_f64; z_norm.len()]
    } else {
        for z in &mut z_norm {
            *z = (*z - mean)/std_dev;
        }
        z_norm
    }

}

fn euclidean_distance(ts1: &[f64], ts2: &[f64]) -> f64 {
    // check if they are same length
    let mut distance = 0.0_f64;
    for i in 0..ts1.len() {
        //check for overflows
        distance += (ts1[i] - ts2[i]).powf(2.0);
    }
    distance.sqrt()
}

#[cfg(test)]

mod tests {
    use super::*;

   #[test]
    fn example_1() {
        let series: Vec<i32> = vec![
    31, 4, 22,                      // 0-2: noise
    10, 13, 17, 19, 17, 13, 10, 8,  // 3-10: motif A
    27, 2, 35, 33,                  // 11-14: noise
    20, 28, 22, 30, 24, 32,         // 15-20: motif B
    5, 41, 38,                      // 21-23: noise
    50, 59, 71, 77, 71, 59, 50, 44, // 24-31: motif A (3x amplitude)
    12, 29,                         // 32-33: noise
    -10, 6, -6, 10, -2, 14,         // 34-39: motif B (2x amplitude)
];
        let profile = matrix_profile(series, 7).0;
        println!("{profile:#?}");
    }


}