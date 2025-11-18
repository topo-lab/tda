# Distribution Plan for GUDHI-WASM-Alpha

This document outlines the distribution strategy, build configuration, and publishing workflow for gudhi-wasm-alpha.

## Three-Tier Distribution Strategy

We use a **unified configuration** that supports three distribution methods without requiring separate setups.

### Tier 1: NPM Package (Primary Distribution)

**Target Users:** JavaScript/TypeScript developers who want easy installation

**How It Works:**
```bash
# Publishing (when ready)
npm version patch        # Bump version (0.1.0 -> 0.1.1)
npm publish             # Auto-builds WASM + runs tests

# User installation
npm install gudhi-wasm-alpha
```

**Configuration:**
- `package.json` "files" field includes `dist/` folder
- `prepublishOnly` script: `npm run build && npm test`
- `.npmignore` excludes dev files (tests, demos, benchmarks)
- WASM binary (914KB) included in npm package

**What Gets Published:**
- ✅ `dist/` - Pre-built WASM + compiled TypeScript
- ✅ `src/` - TypeScript source for source maps
- ✅ `package.json`, `README.md`, `LICENSE`
- ❌ Tests, demos, benchmarks, build scripts (excluded)

**Industry Standard:**
- opencv-wasm: 40MB on npm ✅
- @tensorflow/tfjs-backend-wasm: ~5MB on npm ✅
- **gudhi-wasm-alpha: 914KB** ← Excellent size!

---

### Tier 2: GitHub Releases (Direct Download)

**Target Users:** Users who want pre-built binaries without npm

**How It Works:**
```bash
# Create release tarball
npm run prepare:release

# Tag and push
git tag -a v0.1.0 -m "Release v0.1.0"
git push origin v0.1.0

# Upload to GitHub Releases
gh release create v0.1.0 gudhi-wasm-release.tar.gz \
  --title "v0.1.0 - Comprehensive TDA Toolkit" \
  --notes "Pre-built WASM binaries included"
```

**User Download:**
```bash
wget https://github.com/Topology-Intelligence/gudhi-wasm-alpha/releases/download/v0.1.0/gudhi-wasm-release.tar.gz
tar -xzf gudhi-wasm-release.tar.gz
```

**What's Included:**
- `dist/` - Pre-built WASM + JavaScript
- `package.json` - Package metadata
- `README.md` - Documentation
- `LICENSE` - License file

---

### Tier 3: Build from Source (For Developers)

**Target Users:** Contributors, developers, custom build requirements

**How It Works:**
```bash
git clone https://github.com/Topology-Intelligence/gudhi-wasm-alpha.git
cd gudhi-wasm-alpha
npm install
npm run build
```

**Prerequisites:**
- Emscripten SDK 3.1.6+ (`source emsdk_env.sh`)
- GUDHI headers (set `GUDHI_INCLUDE_DIR` if not in default paths)
- CGAL headers (set `CGAL_INCLUDE_DIR` if not in default paths)
- Node.js 18+

**Configuration:**
- `.gitignore` excludes `dist/` folder (keeps repo clean)
- Users build from source with full control
- All source code available for inspection/modification

---

## Build Configuration

### Current Setup

**Build Mode:** Release (default)
- Optimization: `-O3`
- C++ Standard: `c++20`
- WASM Size: **914KB** (macOS/Homebrew) or **820KB** (Linux)

**Available Build Modes:**
```bash
# Release build (optimized)
npm run build

# Debug build (with symbols)
BUILD_MODE=debug npm run build:wasm

# Size-optimized build
BUILD_MODE=size npm run build:wasm
```

### Build Warnings Analysis

**Current Warnings:** 10 warnings (all from third-party libraries)

| Source | Count | Severity | Action |
|--------|-------|----------|--------|
| GUDHI headers | 6 | Low | None - third-party code |
| Boost/CGAL | 3 | Medium | None - battle-tested libraries |
| Emscripten | 1 | Low | None - WebAssembly limitation |

**Breakdown:**

1. **Unused parameters** (6 warnings)
   - Source: `/usr/local/include/gudhi/Points_off_io.h`, `Bitmap_cubical_complex_base.h`
   - Impact: None - harmless
   - Fix: Not applicable (third-party code)

2. **const qualifier on return** (1 warning)
   - Source: `/usr/local/include/gudhi/Cech_complex.h:114`
   - Impact: None - doesn't affect behavior
   - Fix: Not applicable (third-party code)

3. **Unused lambda capture** (1 warning)
   - Source: `/usr/local/include/gudhi/Simplex_tree.h:2058`
   - Impact: None - minor inefficiency
   - Fix: Not applicable (third-party code)

4. **memmove non-trivial-copyable** (1 warning)
   - Source: `/opt/homebrew/include/boost/container/detail/copy_move_algo.hpp:231`
   - Impact: Low - Boost uses this pattern intentionally for performance
   - Fix: Not applicable (Boost internal optimization)

5. **Unsupported rounding mode** (1 warning)
   - Source: Emscripten compiler
   - Impact: None - WebAssembly limitation, expected
   - Fix: Not applicable (platform limitation)

### Recommendation: Leave Warnings As-Is ✅

**Reasons:**
- ✅ All warnings from third-party libraries (GUDHI, CGAL, Boost)
- ✅ Zero warnings from project code
- ✅ No functional impact (all tests pass)
- ✅ Professional approach (strict compiler settings)
- ✅ Transparency (see all compiler output)

**If Suppression Needed:**

Could add to `build_ph.sh` (not recommended):
```bash
COMPILE_FLAGS=(
    # ... existing flags ...
    -Wno-unused-parameter
    -Wno-ignored-qualifiers
    -Wno-unused-lambda-capture
    -Wno-nontrivial-memaccess
)
```

**Cons of suppression:**
- ❌ Might hide real issues in project code
- ❌ Less transparent
- ❌ Non-standard (most projects show third-party warnings)

---

## Publishing Workflow

### Pre-Release Checklist

- [ ] All tests passing: `npm test`
- [ ] TypeScript type checking: `npm run typecheck`
- [ ] Build successful: `npm run build`
- [ ] Version bumped in `package.json`
- [ ] CHANGELOG updated (if maintained)
- [ ] All changes committed and pushed
- [ ] Clean working directory: `git status`

### NPM Publishing Steps

1. **Dry Run (Verify Contents):**
   ```bash
   npm pack
   tar -tzf gudhi-wasm-alpha-0.1.0.tgz
   ```

   **Expected contents:**
   - `package/dist/persistent_cohomology.wasm` (914KB)
   - `package/dist/persistent_cohomology.mjs`
   - `package/dist/*.js` (compiled TypeScript)
   - `package/dist/*.d.ts` (type definitions)
   - `package/src/*.ts` (source TypeScript)
   - `package/package.json`
   - `package/README.md`

2. **Login to npm (First Time):**
   ```bash
   npm login
   npm whoami  # Verify login
   ```

3. **Publish:**
   ```bash
   npm publish

   # For scoped packages (if switching to @topology-intelligence/gudhi-wasm):
   npm publish --access public
   ```

   **What happens automatically:**
   - `prepublishOnly` runs `npm run build && npm test`
   - WASM compiled from C++ source
   - TypeScript compiled to JavaScript
   - All tests run (must pass)
   - Package uploaded to npm registry

4. **Verify Publication:**
   ```bash
   npm info gudhi-wasm-alpha
   ```

### GitHub Release Steps

1. **Prepare Release Tarball:**
   ```bash
   npm run prepare:release
   # Creates: gudhi-wasm-release.tar.gz
   ```

2. **Create Git Tag:**
   ```bash
   git tag -a v0.1.0 -m "Release v0.1.0 - Comprehensive TDA Toolkit"
   git push origin v0.1.0
   ```

3. **Create GitHub Release (Option A: CLI):**
   ```bash
   gh release create v0.1.0 \
     gudhi-wasm-release.tar.gz \
     --title "v0.1.0 - Comprehensive TDA Toolkit" \
     --notes "$(cat RELEASE_NOTES.md)"
   ```

4. **Create GitHub Release (Option B: Manual):**
   - Go to https://github.com/Topology-Intelligence/gudhi-wasm-alpha/releases/new
   - Choose tag: `v0.1.0`
   - Upload: `gudhi-wasm-release.tar.gz`
   - Add release notes (see template below)
   - Click "Publish release"

### Release Notes Template

```markdown
## Features

- ✨ Simplicial Complexes: Alpha, Rips, Čech, Cubical
- ✨ Persistent Homology computation with configurable coefficient fields
- ✨ Distance Metrics: Bottleneck and Wasserstein distances
- ✨ Persistence Representations: Betti curves, landscapes, images

## Performance

- ⚡ 914KB WASM module (820KB on Linux)
- ⚡ Near-native C++ performance in browser/Node.js
- ⚡ Zero server dependencies (client-side computation)

## Installation

### NPM
```bash
npm install gudhi-wasm-alpha
```

### Direct Download
Download `gudhi-wasm-release.tar.gz` from this release

### Build from Source
```bash
git clone https://github.com/Topology-Intelligence/gudhi-wasm-alpha.git
cd gudhi-wasm-alpha
npm install && npm run build
```

## Known Limitations

- Maximum 200 points for Rips complex (WASM 2GB memory limit)
- Inexact kernel (Epick_d) for WebAssembly compatibility
- See [MISSING_FEATURES.md](MISSING_FEATURES.md) for unimplemented GUDHI features

## Documentation

- [README.md](README.md) - Complete API reference
- [RELEASE.md](RELEASE.md) - Publishing guide
- [MISSING_FEATURES.md](MISSING_FEATURES.md) - Feature roadmap
```

---

## Version Numbering (Semantic Versioning)

Format: `MAJOR.MINOR.PATCH` (e.g., `1.2.3`)

- **MAJOR** (1.0.0) - Breaking API changes
- **MINOR** (0.2.0) - New features, backward compatible
- **PATCH** (0.1.1) - Bug fixes, backward compatible

### Bumping Versions

```bash
# Patch: 0.1.0 → 0.1.1
npm version patch

# Minor: 0.1.0 → 0.2.0
npm version minor

# Major: 0.1.0 → 1.0.0
npm version major
```

This automatically:
1. Updates `package.json`
2. Creates git commit
3. Creates git tag

Then push:
```bash
git push && git push --tags
```

---

## Current Status

### ✅ Completed

- [x] Three-tier distribution setup
- [x] `.npmignore` configuration
- [x] `prepublishOnly` script (auto-build + test)
- [x] `prepare:release` script (GitHub tarball)
- [x] README with installation instructions
- [x] RELEASE.md with publishing guide
- [x] Build system with WASM compilation
- [x] Comprehensive test suite
- [x] TypeScript type safety
- [x] Performance benchmarks framework

### 📋 Alpha Stage (v0.1.x)

**Current version:** 0.1.0

**Status:** Not yet published to npm

**Features:**
- 13 TDA operations implemented
- 914KB WASM module (820KB on Linux)
- Full TypeScript API
- 16 test suites passing

**Known Issues:**
- No LICENSE file (needed for `prepare:release`)
- Repository URL placeholder in `package.json`
- No CHANGELOG yet

### 🚀 Ready for Beta (v0.2.0)

**Before publishing:**

1. **Add LICENSE file:**
   ```bash
   # Choose license (MIT recommended)
   echo "MIT License..." > LICENSE
   ```

2. **Update repository URL in package.json:**
   ```json
   "repository": {
     "type": "git",
     "url": "https://github.com/Topology-Intelligence/gudhi-wasm-alpha"
   }
   ```

3. **Run final checks:**
   ```bash
   npm run typecheck  # Type safety
   npm test          # All tests
   npm run build     # Full build
   npm pack          # Verify contents
   ```

4. **Publish:**
   ```bash
   npm publish
   ```

### 🎯 Production Ready (v1.0.0)

**Recommended improvements:**

- [ ] Performance benchmarks (compare WASM vs native GUDHI)
- [ ] CI/CD pipeline (GitHub Actions)
- [ ] Browser compatibility testing (Chrome, Firefox, Safari, Edge)
- [ ] Documentation site (GitHub Pages)
- [ ] CDN distribution (unpkg.com / jsdelivr.com)
- [ ] Scoped package: `@topology-intelligence/gudhi-wasm`
- [ ] Code coverage reports
- [ ] Example applications/demos
- [ ] CHANGELOG maintenance

---

## Architecture Summary

```
gudhi-wasm-alpha/
├── src/                          # Source code
│   ├── persistent_cohomology.cpp # C++ WASM implementation (GUDHI bindings)
│   ├── persistent_cohomology.ts  # TypeScript wrapper
│   └── types.ts                  # Type definitions
├── dist/                         # Build output (gitignored, included in npm)
│   ├── persistent_cohomology.wasm  # 914KB WebAssembly module
│   ├── persistent_cohomology.mjs   # ES6 module loader
│   ├── *.js                        # Compiled TypeScript
│   └── *.d.ts                      # Type declarations
├── test/                         # Test suites (excluded from npm)
├── benchmarks/                   # Performance tests (excluded from npm)
├── package.json                  # NPM configuration
├── .npmignore                    # NPM inclusion/exclusion rules
├── .gitignore                    # Git exclusion rules
└── RELEASE.md                    # Publishing guide
```

**Key Files for Distribution:**

| File | Git | NPM | GitHub Release |
|------|-----|-----|----------------|
| `src/*.ts` | ✅ | ✅ | ❌ |
| `dist/*.wasm` | ❌ | ✅ | ✅ |
| `dist/*.js` | ❌ | ✅ | ✅ |
| `test/` | ✅ | ❌ | ❌ |
| `benchmarks/` | ✅ | ❌ | ❌ |
| `package.json` | ✅ | ✅ | ✅ |
| `README.md` | ✅ | ✅ | ✅ |
| `LICENSE` | ✅ | ✅ | ✅ |

---

## FAQ

### Q: Why is dist/ gitignored but included in npm?

**A:** Clean separation of concerns:
- **Git:** Source code repository (keep clean, no build artifacts)
- **NPM:** Distribution package (include binaries for easy use)
- **GitHub Releases:** Pre-built downloads (include binaries)

### Q: Do users need Emscripten to use the npm package?

**A:** No! The npm package includes pre-built WASM binaries. Only developers building from source need Emscripten.

### Q: Can I publish to both npm and GitHub Releases?

**A:** Yes! They serve different audiences. Publish to both for maximum reach.

### Q: What about CI/CD?

**A:** Future enhancement. For now, manual publishing with `prepublishOnly` ensures quality.

### Q: Should I use a scoped package (@topology-intelligence/gudhi-wasm)?

**A:** For production (v1.0.0), yes. Scoped packages:
- Show organization ownership
- Avoid name conflicts
- Professional appearance
- Can be published for free as public packages

### Q: How to test the npm package before publishing?

**A:** Use `npm pack` and test locally:
```bash
npm pack
mkdir test-install && cd test-install
npm install ../gudhi-wasm-alpha-0.1.0.tgz
node -e "import('gudhi-wasm-alpha').then(console.log)"
```

---

## Contact & Support

**Issues:** https://github.com/Topology-Intelligence/gudhi-wasm-alpha/issues
**Documentation:** See README.md
**Publishing Guide:** See RELEASE.md
**Feature Roadmap:** See MISSING_FEATURES.md

---

## Summary

✅ **Ready to publish** - Distribution infrastructure complete
✅ **No separate setup needed** - One config for all three tiers
✅ **Professional quality** - Follows industry standards
✅ **914KB WASM** - Excellent size for comprehensive TDA toolkit

**Recommendation:** Add LICENSE file, update repository URL, then publish v0.1.0 when ready.
