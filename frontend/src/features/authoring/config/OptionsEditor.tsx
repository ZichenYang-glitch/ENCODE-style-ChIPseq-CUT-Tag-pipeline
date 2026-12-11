import Form from '@rjsf/core';
import { workbenchRjsf } from '../../../components/rjsf';
import type { RJSFSchema } from '@rjsf/utils';
import { rjsfValidator } from '../../../contracts/schemaContract';
import type { JsonObject } from '../../../contracts/types';
import { Panel, PanelHeader } from '../../../components/ui/panel';

export function OptionsEditor({ schema, value, onChange }: { schema: RJSFSchema; value: JsonObject; onChange: (value: JsonObject) => void }) {
  return (
    <Panel><PanelHeader title="Options · execution behavior"><p className="m-0 text-xs text-ink-muted">Schema-controlled options only. Resume and cancellation live in Run Console, not here.</p></PanelHeader><div className="p-3"><Form {...workbenchRjsf} className="rjsf" schema={schema} formData={value} validator={rjsfValidator} liveOmit={false} liveValidate="onBlur" noHtml5Validate showErrorList={false} onChange={(event) => onChange(event.formData as JsonObject)}><span /></Form></div></Panel>
  );
}
