import Form from '@rjsf/core';
import { workbenchRjsf } from '../../../components/rjsf';
import type { RJSFSchema } from '@rjsf/utils';
import { rjsfValidator } from '../../../contracts/schemaContract';
import type { JsonObject } from '../../../contracts/types';
import { Panel, PanelHeader } from '../../../components/ui/panel';

export function OptionsEditor({ schema, value, onChange }: { schema: RJSFSchema; value: JsonObject; onChange: (value: JsonObject) => void }) {
  return (
    <Panel>
      <PanelHeader title="Execution options" />
      <div className="p-3">
        <Form
          {...workbenchRjsf}
          className="rjsf"
          idPrefix="options"
          schema={schema}
          formData={value}
          validator={rjsfValidator}
          liveOmit={false}
          liveValidate="onBlur"
          noHtml5Validate
          showErrorList={false}
          onChange={(event) => onChange(event.formData as JsonObject)}
        >
          <span />
        </Form>
      </div>
    </Panel>
  );
}
