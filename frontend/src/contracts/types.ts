export type JsonValue = null | boolean | number | string | JsonValue[] | {
  [key: string]: JsonValue;
};
export type JsonObject = { [key: string]: JsonValue };

export interface WorkflowInputLimits {
  max_request_bytes: number;
  max_sample_rows: number;
  max_sample_columns: number;
  max_sample_column_name_length: number;
  max_sample_cell_length: number;
}

export interface WorkflowSchemaResponse {
  schema_version: string;
  schema_dialect: string;
  coverage: { config: string; samples: string; options: string };
  authoring_modes: { config: string[]; samples: string[]; options: string[] };
  input_modes: { config: string[]; samples: string[]; options: string[] };
  limits: WorkflowInputLimits;
  config_schema: unknown;
  sample_schema: unknown;
  option_schema: unknown;
}

export type SampleCell = string | number;
export type SampleTransportRow = Record<string, SampleCell>;

export interface DraftSampleRow {
  row_id: string;
  cells: Record<string, string>;
}

export interface DraftIdentity {
  draft_id: string;
  base_revision: number;
  contract_sha256: string;
}

export interface ValidationRequest extends Partial<DraftIdentity> {
  mode: 'shadow' | 'issue_snapshot';
  config: JsonObject;
  options: JsonObject;
  samples: SampleTransportRow[];
}
