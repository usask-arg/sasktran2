use std::env;
use std::fs;
use std::path::{Path, PathBuf};

fn main() {
    let _ = cxx_build::bridge("src/math/wigner.rs");
    let _ = cxx_build::bridge("src/math/gaussquad.rs");
    let _ = cxx_build::bridge("src/raytracer/cxx.rs");
    let _ = cxx_build::bridge("src/lib.rs");
    //.file("src/math/gaussquad.rs");

    materialize_target_cxxbridge();
}

/// cxx-build exposes the generated bridge files in `target/cxxbridge/` as
/// relative symlinks into OUT_DIR. On Windows with newer cargo (whose OUT_DIR
/// mixes `\` and `/`) those symlinks don't resolve, which breaks the
/// standalone CMake build that reads from `target/cxxbridge/`. Replace them
/// with regular copies of the generated files.
fn materialize_target_cxxbridge() {
    let out_dir = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let Some(target_dir) = find_target_dir(&out_dir) else {
        return;
    };
    let crate_name = env::var("CARGO_PKG_NAME").unwrap();
    let dest = target_dir.join("cxxbridge").join(&crate_name);
    for kind in ["sources", "include"] {
        let src = out_dir.join("cxxbridge").join(kind).join(&crate_name);
        copy_tree(&src, &dest);
    }
}

/// Mirrors cxx-build's own lookup of the cargo target directory.
fn find_target_dir(out_dir: &Path) -> Option<PathBuf> {
    if let Some(target_dir) = env::var_os("CARGO_TARGET_DIR") {
        let target_dir = PathBuf::from(target_dir);
        return target_dir.is_absolute().then_some(target_dir);
    }
    out_dir
        .ancestors()
        .find(|dir| dir.join(".rustc_info.json").exists() || dir.join("CACHEDIR.TAG").exists())
        .map(Path::to_path_buf)
}

fn copy_tree(src: &Path, dest: &Path) {
    let Ok(entries) = fs::read_dir(src) else {
        return;
    };
    for entry in entries.flatten() {
        let src_path = entry.path();
        let dest_path = dest.join(entry.file_name());
        if src_path.is_dir() {
            copy_tree(&src_path, &dest_path);
        } else if src_path
            .extension()
            .is_some_and(|ext| ext == "h" || ext == "cc")
        {
            let _ = fs::create_dir_all(dest);
            // Remove the symlink first so the copy doesn't write through it.
            let _ = fs::remove_file(&dest_path);
            if let Err(err) = fs::copy(&src_path, &dest_path) {
                println!(
                    "cargo:warning=failed to copy {} to {}: {err}",
                    src_path.display(),
                    dest_path.display()
                );
            }
        }
    }
}
