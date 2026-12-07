{
  description = "houki — PBWT-accelerated iHS scans";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
  };

  outputs = { self, nixpkgs }:
    let
      systems = [ "x86_64-linux" "aarch64-linux" "x86_64-darwin" "aarch64-darwin" ];
      forAll = f: nixpkgs.lib.genAttrs systems (system: f system nixpkgs.legacyPackages.${system});
      # The versions of the other tools the benchmarks run (one pin file;
      # docs/testing.md, "A new version of selscan, hapbin or rehh").
      pins = builtins.fromJSON (builtins.readFile ./bench/tools.json);
    in
    {
      packages = forAll (system: pkgs: {
        default = pkgs.rustPlatform.buildRustPackage {
          pname = "houki";
          # The version is Cargo.toml's, so the two cannot drift apart.
          version = (builtins.fromTOML (builtins.readFile ./Cargo.toml)).package.version;
          src = ./.;
          cargoLock.lockFile = ./Cargo.lock;
          # The test suite needs the committed fixture, which is in src.
          doCheck = true;
          meta = with pkgs.lib; {
            description = "PBWT-accelerated iHS scans for positive selection";
            license = licenses.gpl3Plus;
            platforms = platforms.unix;
            mainProgram = "houki";
          };
        };
      });

      devShells = forAll (system: pkgs:
        let
          # Panel generation. scikit-allel, needed only for the cross-check,
          # is not in nixpkgs; `make venv` pip-installs it. pyslim, scipy and
          # matplotlib serve the simulation study (docs/research.md).
          python = pkgs.python3.withPackages (ps: with ps; [
            matplotlib
            msprime
            numpy
            pip
            pyslim
            scipy
            tskit
            virtualenv
          ]);

          # SLiM, the forward simulator, is not in nixpkgs. The simulation study
          # needs it for sweeps msprime cannot model: during a size change, in
          # one of two populations, from recurrent mutation.
          slim = pkgs.stdenv.mkDerivation rec {
            pname = "slim";
            version = "5.2";
            src = pkgs.fetchFromGitHub {
              owner = "MesserLab";
              repo = "SLiM";
              rev = "v${version}";
              hash = "sha256-gZd++3puztnjFjnc0GlkpZWG2oZlzY4I+8fOW5G8vWY=";
            };
            nativeBuildInputs = [ pkgs.cmake ];
            cmakeFlags = [ "-DBUILD_SLIMGUI=OFF" ];
            doCheck = false;
          };

          # hapbin (Maclean et al. 2015), for the comparison of tools in
          # docs/benchmarks.md; not in nixpkgs. Built as upstream builds it:
          # its CMake default is -march=native, which nixpkgs' compiler
          # wrapper would otherwise strip. No MPI.
          hapbin = pkgs.stdenv.mkDerivation rec {
            pname = "hapbin";
            version = pins.hapbin.version;
            src = pkgs.fetchFromGitHub {
              inherit (pins.hapbin) owner repo rev hash;
            };
            sourceRoot = "${src.name}/src";
            nativeBuildInputs = [ pkgs.cmake ];
            cmakeFlags = [ "-DUSE_MPI=OFF" "-DMARCH_NATIVE=ON" "-DCMAKE_POLICY_VERSION_MINIMUM=3.5" ];
            env.NIX_ENFORCE_NO_NATIVE = "0";
            # The tools link upstream's shared library: install it beside
            # them and point their RPATH there instead of the build tree.
            installPhase = ''
              mkdir -p $out/bin $out/lib
              cp libhapbin.so* $out/lib/
              cp ihsbin xpehhbin ehhbin hapbinconv $out/bin/
              for b in $out/bin/*; do
                keep=$(patchelf --print-rpath $b | tr ':' '\n' | grep -v '^/build' | paste -sd:)
                patchelf --set-rpath "$out/lib:$keep" $b
              done
            '';
          };

          # rehh (Gautier and Vitalis 2012; Gautier et al. 2017), likewise for
          # docs/benchmarks.md, at the pinned version from CRAN (the current
          # release, or the archive once a newer one is out) rather than
          # whatever nixpkgs carries. data.table and R.utils read gzipped VCF.
          rehh = pkgs.rPackages.rehh.overrideAttrs (_: {
            version = pins.rehh.version;
            name = "r-rehh-${pins.rehh.version}";
            src = pkgs.fetchurl {
              urls = [
                "https://cran.r-project.org/src/contrib/rehh_${pins.rehh.version}.tar.gz"
                "https://cran.r-project.org/src/contrib/Archive/rehh/rehh_${pins.rehh.version}.tar.gz"
              ];
              hash = pins.rehh.hash;
            };
          });
          rEnv = pkgs.rWrapper.override {
            packages = [ rehh pkgs.rPackages.data_table pkgs.rPackages.R_utils ];
          };
        in
        {
          default = pkgs.mkShell {
            packages = with pkgs; [
              # Rust
              cargo
              rustc
              clippy
              rustfmt
              rust-analyzer
              cargo-license   # licence audit (THIRD_PARTY.md)

              # Panel generation, cross-checks, benchmarks
              python
              slim

              # The other EHH tools of docs/benchmarks.md
              hapbin
              rEnv

              # Benchmarking and profiling
              hyperfine
              linuxPackages.perf
              valgrind
              time        # GNU time -v: wall clock and peak RSS
              heaptrack

              # Real panels: per-chromosome split, bgzip, tabix
              bcftools
              htslib

              # Building the selscan baseline from source
              gcc
              gnumake
              git
              zlib
            ];

            shellHook = ''
              echo "houki devshell"
              echo "  make check        fast gates (fmt, lint, tests)"
              echo "  make bench        fast benchmark against the baseline"
              echo "  make tools        build selscan ${pins.selscan.version} (bench/tools.json)"
              echo "  make help         all targets"
              # Keep cargo's artefacts inside the tree rather than in $HOME.
              export CARGO_HOME="$PWD/.cargo-home"
            '';
          };
        });
    };
}
