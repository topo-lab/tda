import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'
import { resolve } from 'path'

// https://vite.dev/config/
export default defineConfig({
  plugins: [react()],
  server: {
    // Allow serving files from parent dist directory
    fs: {
      allow: ['..']
    }
  },
  resolve: {
    alias: {
      // Alias for the WASM module from parent directory
      '@gudhi': resolve(import.meta.dirname, '../dist')
    }
  },
  optimizeDeps: {
    // Don't pre-bundle the WASM module
    exclude: ['../dist/persistent_cohomology.mjs']
  },
  build: {
    rollupOptions: {
      // Don't bundle the WASM file itself
      external: [/\.wasm$/]
    }
  }
})
