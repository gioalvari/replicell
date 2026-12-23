// Header-only templates with placeholder rows. They are format guides, not data.

export const TEMPLATES = {
  counts: {
    file: "counts-template.tsv",
    text: "gene\tdonor_01\tdonor_02\tdonor_03\nGENE_A\t0\t12\t5\nGENE_B\t140\t98\t201\n",
  },
  donors: {
    file: "donors-template.tsv",
    text: "donor\tgroup\tage\ndonor_01\tcase\t54\ndonor_02\tcontrol\t61\ndonor_03\tcase\t47\n",
  },
  signature: {
    file: "signature-template.tsv",
    text: "gene\tdirection\nGENE_A\tup\nGENE_B\tdown\n",
  },
} as const;

export type FileKey = keyof typeof TEMPLATES;
