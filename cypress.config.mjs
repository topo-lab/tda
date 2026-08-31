import { defineConfig } from 'cypress';

export default defineConfig({
  e2e: {
    // The review server (examples/review/serve.mjs) binds 127.0.0.1:5179.
    baseUrl: 'http://127.0.0.1:5179',
    specPattern: 'cypress/e2e/**/*.cy.js',
    supportFile: false,
    video: false,
    viewportWidth: 1440,
    viewportHeight: 1000,
    // Element screenshots: keep panels clear of the sticky control bar.
    scrollBehavior: 'center',
    defaultCommandTimeout: 10000,
  },
});
