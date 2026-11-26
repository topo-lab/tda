import { defineCollection, z } from "astro:content";
import { docsLoader } from "@astrojs/starlight/loaders";
import { docsSchema } from "@astrojs/starlight/schema";

export const collections = {
  docs: defineCollection({
    loader: docsLoader(),
    // lede: one or two sentences under the page title (PageTitle.astro).
    schema: docsSchema({ extend: z.object({ lede: z.string().optional() }) }),
  }),
};
