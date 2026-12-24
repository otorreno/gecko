//! Optional native CUDA build script.
//!
//! When built WITHOUT `--features cuda-native`, this script exits immediately so the
//! workspace compiles cleanly on macOS, Windows, and CPU-only Linux CI runners.
//! When built WITH `--features cuda-native`, it compiles `cuda/*.cu` with `nvcc` into
//! `libgecko_cuda_kernels.a` and links `cudart`.

use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rustc-check-cfg=cfg(has_cuda_kernels)");
    println!("cargo:rerun-if-env-changed=GECKO_CUDA_ARCH");
    println!("cargo:rerun-if-env-changed=CUDA_HOME");
    println!("cargo:rerun-if-env-changed=CUDA_PATH");
    println!("cargo:rerun-if-env-changed=NVCC");

    let cuda_sources = [
        "cuda/cuda_cub_ops.cuh",
        "cuda/cuda_cub_ops.cu",
        "cuda/cuda_common.cuh",
        "cuda/cuda_index.cu",
        "cuda/cuda_query.cu",
        "cuda/cuda_extend.cu",
        "cuda/cuda_minimizer.cu",
        "cuda/cuda_bridge.cu",
    ];
    for src in &cuda_sources {
        println!("cargo:rerun-if-changed={src}");
    }

    if env::var_os("CARGO_FEATURE_CUDA_NATIVE").is_none() {
        return;
    }

    let out_dir = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR not set"));
    let nvcc = env::var("NVCC").unwrap_or_else(|_| "nvcc".to_string());
    let arch_str = env::var("GECKO_CUDA_ARCH")
        .ok()
        .filter(|s| !s.trim().is_empty())
        .unwrap_or_else(|| {
            "-gencode arch=compute_75,code=sm_75 \
             -gencode arch=compute_80,code=sm_80 \
             -gencode arch=compute_86,code=sm_86 \
             -gencode arch=compute_89,code=sm_89 \
             -gencode arch=compute_89,code=compute_89"
                .to_string()
        });
    let arch_flags: Vec<&str> = arch_str.split_whitespace().collect();

    // Put cuda_cub_ops.cu FIRST so on 2-vCPU boxes (e.g. Colab) the heaviest TU starts immediately
    // alongside the lighter kernel TUs (LPT scheduling).
    let cu_files: [(&str, &str, bool); 6] = [
        ("cuda/cuda_cub_ops.cu", "cuda_cub_ops.o", false),
        ("cuda/cuda_query.cu", "cuda_query.o", true),
        ("cuda/cuda_minimizer.cu", "cuda_minimizer.o", true),
        ("cuda/cuda_index.cu", "cuda_index.o", true),
        ("cuda/cuda_bridge.cu", "cuda_bridge.o", true),
        ("cuda/cuda_extend.cu", "cuda_extend.o", true),
    ];

    let stamp_path = out_dir.join("nvcc_arch.stamp");
    let stamp_val = format!("{nvcc}\n{arch_str}\n");
    let stamp_ok = std::fs::read_to_string(&stamp_path).ok().as_deref() == Some(stamp_val.as_str());
    let cub_hdr_mtime = std::fs::metadata("cuda/cuda_cub_ops.cuh")
        .and_then(|m| m.modified())
        .ok();
    let common_mtime = std::fs::metadata("cuda/cuda_common.cuh")
        .and_then(|m| m.modified())
        .ok();
    let build_rs_mtime = std::fs::metadata("build.rs")
        .and_then(|m| m.modified())
        .ok();

    let mut obj_paths = Vec::with_capacity(cu_files.len());
    let mut stale: Vec<(&str, PathBuf)> = Vec::new();
    for (src, obj_name, uses_common) in &cu_files {
        let obj_path = out_dir.join(obj_name);
        let obj_mtime = std::fs::metadata(&obj_path).and_then(|m| m.modified()).ok();
        let src_mtime = std::fs::metadata(src).and_then(|m| m.modified()).ok();
        let up_to_date = stamp_ok
            && match (obj_mtime, src_mtime, cub_hdr_mtime, common_mtime, build_rs_mtime) {
                (Some(om), Some(sm), Some(chm), Some(cm), Some(bm)) => {
                    om >= sm && om >= chm && om >= bm && (!uses_common || om >= cm)
                }
                _ => false,
            };
        if !up_to_date {
            stale.push((*src, obj_path.clone()));
        }
        obj_paths.push(obj_path);
    }

    let rebuilt_any = !stale.is_empty();
    if rebuilt_any {
        let n_cpus = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(2);
        let max_workers = stale.len().min(n_cpus).max(1);
        let nvcc_threads = (n_cpus / max_workers).max(1).to_string();
        let next_idx = std::sync::atomic::AtomicUsize::new(0);

        std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(max_workers);
            for _ in 0..max_workers {
                handles.push(s.spawn(|| {
                    loop {
                        let i = next_idx.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= stale.len() {
                            break;
                        }
                        let (src, ref obj_path) = stale[i];
                        let mut cmd = Command::new(&nvcc);
                        cmd.args([
                            "-O3",
                            "-std=c++17",
                            "-Icuda",
                            "--threads",
                            &nvcc_threads,
                            "-Xcompiler",
                            "-fPIC",
                            "-c",
                        ]);
                        cmd.args(&arch_flags);
                        cmd.arg(src);
                        cmd.arg("-o");
                        cmd.arg(obj_path);

                        let output = cmd.output().unwrap_or_else(|e| {
                            panic!("Failed to execute `{nvcc}` (is CUDA Toolkit installed?): {e}");
                        });
                        if !output.status.success() {
                            let stdout = String::from_utf8_lossy(&output.stdout);
                            let stderr = String::from_utf8_lossy(&output.stderr);
                            panic!(
                                "nvcc failed compiling {src} with status {}\n--- nvcc stdout ---\n{stdout}\n--- nvcc stderr ---\n{stderr}",
                                output.status
                            );
                        }
                    }
                }));
            }
            for h in handles {
                h.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
            }
        });

        let _ = std::fs::write(&stamp_path, &stamp_val);
    }

    let lib_path = out_dir.join("libgecko_cuda_kernels.a");
    if rebuilt_any || !lib_path.exists() {
        let _ = std::fs::remove_file(&lib_path);
        let mut ar = Command::new("ar");
        ar.arg("rcs").arg(&lib_path);
        for obj in &obj_paths {
            ar.arg(obj);
        }
        let status = ar.status().expect("Failed to execute `ar`");
        assert!(status.success(), "`ar` failed with status {status}");
    }

    println!("cargo:rustc-link-search=native={}", out_dir.display());
    println!("cargo:rustc-link-lib=static=gecko_cuda_kernels");

    // Locate CUDA runtime library directory
    let cuda_home = env::var("CUDA_HOME")
        .or_else(|_| env::var("CUDA_PATH"))
        .unwrap_or_else(|_| "/usr/local/cuda".to_string());
    let candidate_lib_dirs = [
        format!("{cuda_home}/lib64"),
        format!("{cuda_home}/lib/x64"),
        "/usr/lib/x86_64-linux-gnu".to_string(),
        "/usr/local/cuda/lib64".to_string(),
    ];
    for dir in &candidate_lib_dirs {
        if PathBuf::from(dir).exists() {
            println!("cargo:rustc-link-search=native={dir}");
        }
    }
    println!("cargo:rustc-link-lib=dylib=cudart");
    println!("cargo:rustc-link-lib=dylib=stdc++");
    println!("cargo:rustc-cfg=has_cuda_kernels");
}
