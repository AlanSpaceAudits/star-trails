//! Scenes of a video from 96 x H gray frames on stdin (ffmpeg -vf scale=96:H,format=gray -f rawvideo -).
//! cargo run --release --example scenes H < frames.raw
use std::io::Read;
fn main() {
    let h: usize = std::env::args().nth(1).expect("height").parse().unwrap();
    let mut raw = vec![];
    std::io::stdin().read_to_end(&mut raw).unwrap();
    let thumbs: Vec<Vec<f32>> = raw.chunks_exact(96 * h).map(|c| c.iter().map(|&v| v as f32).collect()).collect();
    let s = star_trails::scenes::split(&thumbs, 10);
    println!("{} frames, median difference {:.3}", thumbs.len(), s.median_diff);
    println!("transitions (frame numbers from 1): {:?}", s.transitions.iter().map(|t| (t.0 + 1, t.1 + 1)).collect::<Vec<_>>());
    println!("scenes: {:?}", s.scenes.iter().map(|t| (t.0 + 1, t.1 + 1)).collect::<Vec<_>>());
}
