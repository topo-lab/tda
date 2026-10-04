import { defineConfig } from 'cypress';

export default defineConfig({
  e2e: {
    baseUrl: 'http://127.0.0.1:5173',
    specPattern: 'alpha-complex-demo/cypress/e2e/**/*.cy.js',
    supportFile: false,
    defaultCommandTimeout: 15000,
    viewportWidth: 1280,
    viewportHeight: 900,
    video: false,
  },
});
