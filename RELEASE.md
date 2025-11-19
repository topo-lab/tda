# Release Guide

This document describes how to publish gudhi-wasm-alpha using the **Three-Tier Distribution** strategy.

## Three-Tier Distribution Overview

1. **NPM Package** - For JavaScript/TypeScript users who want `npm install`
2. **GitHub Releases** - For users who want pre-built binaries without npm
3. **Build from Source** - For contributors and custom builds (automatic via git)

## Release Checklist

### Pre-Release

- [ ] All tests passing: `npm test`
- [ ] Version bumped in `package.json`
- [ ] CHANGELOG updated (if you maintain one)
- [ ] All changes committed and pushed
- [ ] Clean working directory: `git status`

### Release Process

#### Step 1: Publish to NPM

The `prepublishOnly` script automatically builds and tests before publishing:

```bash
# Dry run to see what will be published
npm pack
tar -tzf gudhi-wasm-alpha-0.1.0.tgz  # Verify contents

# Publish to npm (requires npm login)
npm publish

# For scoped packages (if you switch to @topology-intelligence/gudhi-wasm)
npm publish --access public
```

**What happens:**
1. `prepublishOnly` runs `npm run build && npm test`
2. WASM is compiled (820KB)
3. TypeScript is compiled to JavaScript
4. Tests run to ensure quality
5. Package is published with `dist/` folder included
6. Users can now `npm install gudhi-wasm-alpha`

#### Step 2: Create GitHub Release

```bash
# Build the release tarball
npm run prepare:release

# This creates: gudhi-wasm-release.tar.gz
# Contains: dist/, package.json, README.md, LICENSE

# Create git tag
git tag -a v0.1.0 -m "Release v0.1.0 - Comprehensive TDA Toolkit"
git push origin v0.1.0

# Create GitHub release (manual or via gh CLI)
gh release create v0.1.0 \
  gudhi-wasm-release.tar.gz \
  --title "v0.1.0 - Comprehensive TDA Toolkit" \
  --notes-file RELEASE_NOTES.md

# Or manually:
# 1. Go to https://github.com/Topology-Intelligence/gudhi-wasm-alpha/releases/new
# 2. Choose tag: v0.1.0
# 3. Upload: gudhi-wasm-release.tar.gz
# 4. Add release notes
# 5. Click "Publish release"
```

**What happens:**
- Users can download `gudhi-wasm-release.tar.gz` from GitHub
- Extract and use without npm or build tools
- Perfect for users who don't use npm

#### Step 3: Build from Source (Automatic)

No action needed! Users can clone and build:

```bash
git clone https://github.com/Topology-Intelligence/gudhi-wasm-alpha.git
cd gudhi-wasm-alpha
npm install
npm run build
```

**What happens:**
- `dist/` is gitignored, so not in git
- User runs `npm run build` to compile from source
- Requires Emscripten SDK and GUDHI/CGAL headers

## Version Numbering

We follow [Semantic Versioning](https://semver.org/):

- **MAJOR.MINOR.PATCH** (e.g., 1.2.3)
- **MAJOR** - Breaking changes (e.g., API changes)
- **MINOR** - New features, backward compatible
- **PATCH** - Bug fixes, backward compatible

### Bumping Version

```bash
# Patch release (0.1.0 -> 0.1.1)
npm version patch

# Minor release (0.1.0 -> 0.2.0)
npm version minor

# Major release (0.1.0 -> 1.0.0)
npm version major
```

This automatically:
1. Updates `package.json` version
2. Creates a git commit
3. Creates a git tag

Then:
```bash
git push && git push --tags
```

## Post-Release

- [ ] Verify npm package: `npm info gudhi-wasm-alpha`
- [ ] Test installation: `npm install gudhi-wasm-alpha` in a test project
- [ ] Verify GitHub release appears on releases page
- [ ] Update main README if needed
- [ ] Announce release (if applicable)

## Troubleshooting

### NPM Publish Fails

```bash
# Check if you're logged in
npm whoami

# Login to npm
npm login

# Check package name availability
npm info gudhi-wasm-alpha
```

### Tests Fail During prepublishOnly

```bash
# Run tests manually to debug
npm test

# Skip tests temporarily (NOT RECOMMENDED)
npm publish --no-prepublish
```

### WASM File Not Included in Package

Check `.npmignore` - make sure `dist/` is NOT listed (we want to include it).

```bash
# Verify what will be published
npm pack
tar -tzf gudhi-wasm-alpha-0.1.0.tgz
```

Should include:
- `package/dist/persistent_cohomology.wasm`
- `package/dist/persistent_cohomology.mjs`
- `package/dist/*.js`
- `package/dist/*.d.ts`

## Alpha vs Production

**Current state: Alpha (0.1.x)**

For production release (1.0.0), consider:

1. **Switch to scoped package**: `@topology-intelligence/gudhi-wasm`
2. **Add CI/CD**: Auto-build and test on commits
3. **Performance benchmarks**: Document WASM vs native performance
4. **Browser compatibility**: Test on Chrome, Firefox, Safari, Edge
5. **CDN distribution**: Consider unpkg.com / jsdelivr.com support
6. **Documentation site**: GitHub Pages or similar

## Example Release Notes Template

```markdown
# Release v0.1.0 - Comprehensive TDA Toolkit

## New Features

- ✨ Rips Complex construction from point clouds
- ✨ Čech Complex with minimal enclosing balls
- ✨ Cubical Complex for 1D/2D/3D images
- ✨ Bottleneck and Wasserstein distance metrics
- ✨ Persistence representations (Betti curves, landscapes, images)

## Improvements

- ⚡ 820KB WASM module with full TDA pipeline
- 📚 Comprehensive TypeScript API with full type safety
- ✅ 16 test suites covering all features

## Installation

```bash
npm install gudhi-wasm-alpha
```

Or download from [GitHub Releases](https://github.com/Topology-Intelligence/gudhi-wasm-alpha/releases/tag/v0.1.0).

## Known Limitations

- See [MISSING_FEATURES.md](MISSING_FEATURES.md) for unimplemented GUDHI features
- Maximum 200 points for Rips complex (2GB WASM memory limit)
- Inexact kernel (Epick_d) for numerical stability

## What's Next

- Performance benchmarking vs native GUDHI
- Additional complex types (Witness, Alpha Shapes)
- Sliced Wasserstein distance
- Interactive visualizations
```
