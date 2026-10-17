/** Missing optional installations skip; explicitly selected browsers are required. */
export const browserDisposition = (available, required) => available ? 'RUN' : required ? 'FAIL' : 'SKIP';
