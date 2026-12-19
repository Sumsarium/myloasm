// Only does anything for `--features gpu`: links the cudapoa shim built by gpu/build_shim.sh.
fn main() {
    println!("cargo:rerun-if-env-changed=MYLOASM_GPU_LIB_DIR");
    println!("cargo:rerun-if-env-changed=CUDA_LIB_DIR");
    if std::env::var_os("CARGO_FEATURE_GPU").is_none() {
        return;
    }
    let lib_dir = std::env::var("MYLOASM_GPU_LIB_DIR")
        .expect("--features gpu needs MYLOASM_GPU_LIB_DIR (see gpu/build_shim.sh)");
    let cuda_lib = std::env::var("CUDA_LIB_DIR").expect("--features gpu needs CUDA_LIB_DIR");
    println!("cargo:rustc-link-search=native={}", lib_dir);
    println!("cargo:rustc-link-search=native={}", cuda_lib);
    println!("cargo:rustc-link-lib=static=mylo_cudapoa_shim");
    println!("cargo:rustc-link-lib=static=cudapoa");
    println!("cargo:rustc-link-lib=static=gwbase");
    println!("cargo:rustc-link-lib=dylib=cudart");
    println!("cargo:rustc-link-lib=dylib=stdc++");
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}", cuda_lib);
}
