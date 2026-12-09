import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { readWorkbenchSchema } from '../../frontend/src/features/input-workbench/schemaContract';

const schema = JSON.parse(readFileSync(process.argv[2], 'utf8'));
const parsed = readWorkbenchSchema(schema);
assert.equal(parsed.ok, true);
if (parsed.ok) {
  assert.deepEqual(parsed.value.sampleColumns.map(({ key }) => key), ['sample_id']);
  assert.equal(parsed.value.sampleColumns[0].required, true);
}
assert.deepEqual(schema.authoring_modes, {
  config: ['schema_form', 'yaml'], samples: ['tsv_upload', 'inline_table'], options: ['schema_form'],
});
assert.deepEqual(schema.input_modes, {config: ['object'], samples: ['inline_rows'], options: ['object']});
console.log('readWorkbenchSchema accepted the installed plugin HTTP schema and sample_id column.');
