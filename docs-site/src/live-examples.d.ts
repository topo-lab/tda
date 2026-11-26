declare module "virtual:live-examples" {
  const registry: Record<
    string,
    () => Promise<{ default: (console: Pick<Console, "log">) => Promise<void> }>
  >;
  export default registry;
}
