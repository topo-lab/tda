import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

// https://vite.dev/config/
export default defineConfig({
  plugins: [react()],
  server: {
    fs: {
      // @topolab/tda-wasm is linked from the repository root (file:..), so the dev
      // server must serve ../dist, where its code and tda.wasm are.
      allow: ['..']
    }
  }
})
