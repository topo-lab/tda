/**
 * Engine messages as the API reports them. An engine refusal may begin with
 * the name of the Rust routine that refused (`order_k_delaunay_mosaic_3d: …`);
 * the public functions report the API function's name there instead
 * (`call` in src/load.ts). Recorded engine messages are compared through
 * `apiMessage`.
 */
export const ROUTINE = /^((?:invalid input|input too large): )?[a-z][a-z0-9]*(?:_[a-z0-9]+)+: /;

/** `message` with its leading routine name replaced by `fn`. */
export const apiMessage = (fn, message) => message.replace(ROUTINE, (_, head) => `${head ?? ''}${fn}: `);
