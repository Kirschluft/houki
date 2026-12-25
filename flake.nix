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

        # Beagle 5.5 (Browning et al. 2021), on demand rather than in the
        # devshell: `nix run .#beagle -- gt=... out=...` phases and imputes
        # the unfiltered chicken VCF (docs/research.md 2.4), with the build
        # that phased the chicken panel. Not in nixpkgs: the release jar, run
        # by a headless JRE. BEAGLE_JAVA_OPTS passes JVM options (e.g. -Xmx).
        beagle = pkgs.writeShellScriptBin "beagle" ''
          exec ${pkgs.jre_headless}/bin/java $BEAGLE_JAVA_OPTS -jar ${pkgs.fetchurl {
            url = "https://faculty.washington.edu/browning/beagle/beagle.27Feb25.75f.jar";
            hash = "sha256-cxn0r5Y4vgXBjcwb+4+0GligkpNQfr8NVGF9DkDfWnA=";
          }} "$@"
        '';

        # pyrho (Spence and Song 2019), fine-scale recombination maps from
        # LD under a size history, with ldpop (Kamm et al. 2016) for its
        # lookup tables; neither is in nixpkgs. On demand, like Beagle:
        # `nix run .#pyrho -- make_table ...`. Pinned to their current
        # commits (no tagged releases since 2020).
        pyrho =
          let
            ps = pkgs.python3Packages;
            ldpop = ps.buildPythonPackage {
              pname = "ldpop";
              version = "1.0.2-cceed01";
              format = "setuptools";
              src = pkgs.fetchFromGitHub {
                owner = "popgenmethods";
                repo = "ldpop";
                rev = "cceed0150194ea8bf3415aa9bf3ee002e6b6e480";
                hash = "sha256-EaCc3NF1BB5dFVqrdwrS0LooFWNk2Mhblb743PX0TEc=";
              };
              # "future" is for Python 2 only (ldpop imports from builtins).
              pythonRemoveDeps = [ "future" ];
              dependencies = with ps; [ numpy pandas scipy setuptools ];
              doCheck = false;
              pythonImportsCheck = [ "ldpop" ];
            };
            pyrhoPkg = ps.buildPythonPackage {
              pname = "pyrho";
              version = "0.2.1-fe7d1cf";
              format = "setuptools";
              src = pkgs.fetchFromGitHub {
                owner = "popgenmethods";
                repo = "pyrho";
                rev = "fe7d1cfe1e5b10bee1f1d0828dbf1dc5391d9888";
                hash = "sha256-wIZnxF6vx+bTY+grxX5UYDkqR92Lke/xyO6GOy+z0YA=";
              };
              pythonRemoveDeps = [ "pytest" "importlib_resources" ];
              # pandas 3: .values is read-only (copy-on-write), which pyrho's
              # numba signatures reject, and read_csv lost delim_whitespace.
              # The lookup table is copied once, writable and C-ordered, where
              # it leaves the DataFrame (also in the tests), and whitespace is
              # sep=r'\s+'. pyrho's numerics are otherwise unchanged.
              postPatch = ''
                sed -i 's/\.values\b/.to_numpy(copy=True)/g' tests/tests.py
                substituteInPlace pyrho/size_reader.py \
                  --replace-fail "delim_whitespace=True," "sep=r'\s+',"
                substituteInPlace pyrho/optimizer.py \
                  --replace-fail "table_list = [table.values]" "table_list = [np.array(table.values, order='C')]"
                substituteInPlace pyrho/hyperparameter_optimizer.py \
                  --replace-fail "table=table.values," "table=np.array(table.values, order='C'),"
                substituteInPlace pyrho/utility.py \
                  --replace-fail "curr_table = table.values" "curr_table = np.array(table.values, order='C')"
              '';
              dependencies = with ps; [ cyvcf2 ldpop msprime numba numpy pandas scipy setuptools tables ];
              # pyrho's own tests (numerics against stored tables), as a check
              # of the patch and of the current numba, pandas and msprime.
              nativeCheckInputs = [ ps.pytestCheckHook ];
              enabledTestPaths = [ "tests/tests.py" ];
              preCheck = "export HOME=$TMPDIR PATH=$out/bin:$PATH NUMBA_CACHE_DIR=$TMPDIR";
              pythonImportsCheck = [ "pyrho" ];
            };
          in
          pkgs.writeShellScriptBin "pyrho" ''
            exec ${pkgs.python3.withPackages (_: [ pyrhoPkg ])}/bin/python3 -m pyrho.frontend "$@"
          '';
      });

      devShells = forAll (system: pkgs:
        let
          # Panel generation. scikit-allel, needed only for the cross-check,
          # is not in nixpkgs; `make venv` pip-installs it. pandas, pyslim,
          # scipy and matplotlib serve the simulation study (docs/research.md).
          python = pkgs.python3.withPackages (ps: with ps; [
            demes
            matplotlib
            msprime
            numpy
            pandas
            pip
            pyslim
            scipy
            (stdpopsim ps)
            tskit
            virtualenv
          ]);

          # stdpopsim (Adrion et al. 2020), the catalogue of published
          # demographic models, for the demography study; not in nixpkgs.
          # Pure Python, so the wheel is enough.
          stdpopsim = ps: ps.buildPythonPackage rec {
            pname = "stdpopsim";
            version = "0.3.0";
            format = "wheel";
            src = ps.fetchPypi {
              inherit pname version format;
              dist = "py3";
              python = "py3";
              hash = "sha256-StO2S7a6zLTvdh7OdA1rwDmawHDtQNrZ7vpOJuH5cvg=";
            };
            dependencies = with ps; [ appdirs attrs humanize msprime numpy pyslim ];
            pythonImportsCheck = [ "stdpopsim" ];
          };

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

          # gensel (Han and Manica 2026), the command-line front end of
          # tidygensel's PBWT kernel, likewise for docs/benchmarks.md; not in
          # nixpkgs. Built as upstream builds it (CMake's release build at
          # -O2, the bundled libdeflate), so without the hardening flags
          # that nixpkgs' compiler wrapper adds. Its kernel is a git
          # submodule, and the build reads that commit from git, which the
          # fetched source lacks: the pinned commit is written in.
          gensel = pkgs.stdenv.mkDerivation {
            pname = "gensel";
            version = pins.gensel.version;
            src = pkgs.fetchFromGitHub {
              inherit (pins.gensel) owner repo rev hash;
              fetchSubmodules = true;
            };
            nativeBuildInputs = [ pkgs.cmake ];
            buildInputs = [ pkgs.zlib ];
            hardeningDisable = [ "all" ];
            cmakeFlags = [ "-DGENSEL_BUILD_TESTS=OFF" ];
            postPatch = ''
              substituteInPlace CMakeLists.txt --replace-fail \
                'set(CORE_VERSION "unknown")' \
                'set(CORE_VERSION "${builtins.substring 0 10 pins.gensel.tidygensel}")'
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
          # tidygensel (Han and Manica 2026), the R package around the kernel
          # that gensel compiles, and tidypopgen, which reads a VCF into the
          # file-backed genotypes it scans. Neither pinned version is on
          # CRAN: both come from GitHub at the commits in bench/tools.json.
          # No hardening flags, as for gensel. tidypopgen imports sf, whose
          # dependency s2 asks for C++17 while nixpkgs' abseil needs C++20:
          # s2 is built with C++20 here.
          rPkgs = pkgs.rPackages.override {
            overrides = {
              s2 = pkgs.rPackages.s2.overrideAttrs (old: {
                postPatch = (old.postPatch or "") + ''
                  substituteInPlace src/Makevars.in --replace-fail "CXX_STD = CXX17" "CXX_STD = CXX20"
                '';
              });
            };
          };
          tidypopgen = pkgs.rPackages.buildRPackage {
            name = "tidypopgen-${pins.tidypopgen.version}";
            src = pkgs.fetchFromGitHub {
              inherit (pins.tidypopgen) owner repo rev hash;
            };
            hardeningDisable = [ "all" ];
            buildInputs = [ pkgs.zlib ];
            propagatedBuildInputs = with rPkgs; [
              bigparallelr bigsnpr bigstatsr data_table dplyr foreach generics ggplot2 gtable
              libdeflate lifecycle MASS parallelly patchwork Rcpp RcppEigen RhpcBLASctl rlang
              rmio RSpectra runner sf tibble tidyr tidyselect vctrs
            ];
          };
          tidygensel = pkgs.rPackages.buildRPackage {
            name = "tidygensel-${pins.tidygensel.version}";
            src = pkgs.fetchFromGitHub {
              inherit (pins.tidygensel) owner repo rev hash;
            };
            hardeningDisable = [ "all" ];
            propagatedBuildInputs = [ tidypopgen ] ++ (with rPkgs; [
              bigstatsr dplyr Rcpp rmio tibble vctrs
            ]);
          };
          rEnv = pkgs.rWrapper.override {
            packages = [ rehh tidygensel tidypopgen rPkgs.data_table rPkgs.R_utils ];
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
              gensel
              hapbin
              rEnv

              # Benchmarking and profiling
              perf
              valgrind
              time        # GNU time -v: wall clock and peak RSS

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
