declare module '*persistent_cohomology.mjs' {
  const createModule: (
    options?: import('./alpha_wasm').ModuleOptions
  ) => Promise<import('./alpha_wasm').GudhiAlphaModule>;
  export default createModule;
}
