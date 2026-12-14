import { deepEquals, type ObjectFieldTemplateProps, type RJSFSchema } from '@rjsf/utils';
import { createContext, useContext } from 'react';
import { DraftInputContext } from '../../../components/rjsf';
import { isPlainObject } from '../../../contracts/jsonSafety';
import { parameterDetails, readParameterCatalog, type Parameter } from '../../../contracts/parameterCatalog';
import { rjsfValidator } from '../../../contracts/schemaContract';

const reasons = {
  fixed: 'Fixed by this Pack',
  reference: 'Supplied by the reference profile',
  managed: 'Managed by the site',
  unmapped: 'Not exposed by this Pack',
};

export function parametersForView(schema: RJSFSchema) {
  const items = readParameterCatalog(schema);
  if (!items) return null;

  // An annotation can describe a field, but only properties can supply a control.
  const properties = schema.properties ?? {};
  const parameters = new Map<string, Parameter>();
  for (const item of items) {
    const editable = Object.prototype.hasOwnProperty.call(properties, item.name);
    const status = editable ? 'editable' : item.status === 'editable' ? 'unmapped' : item.status;
    parameters.set(item.name, { ...item, status });
  }
  for (const name of Object.keys(properties)) {
    if (!parameters.has(name)) parameters.set(name, { name, group: 'Pack parameters', status: 'editable' });
  }
  return [...parameters.values()].map(item => ({ ...item, details: parameterDetails(schema, item.name) }));
}

interface ParameterView {
  parameters: (Parameter & { details?: RJSFSchema })[];
  query: string;
  showAll: boolean;
  showHidden: boolean;
}
export const ParameterViewContext = createContext<ParameterView | null>(null);

// The root template arranges the existing RJSF widgets. Filtering never
// changes the schema, form data, validation or the widgets for nested objects.
export function ParameterCatalog({ properties, schema, formData, description }: ObjectFieldTemplateProps) {
  const { parameters, query, showAll, showHidden } = useContext(ParameterViewContext)!;
  const { invalidInputs } = useContext(DraftInputContext);
  const controls = new Map(properties.map(field => [field.name, field.content]));
  const groups = new Map<string, ParameterView['parameters']>();
  for (const item of parameters) {
    const { name, group, hidden, status, details } = item;
    if (query) {
      const title = typeof details?.title === 'string' ? details.title : '';
      if (![name, group, title].some(text => text.toLowerCase().includes(query))) continue;
    } else {
      if (status !== 'editable' && !showAll) continue;
      if (hidden && !showHidden) {
        const modified = details && formData?.[name] !== undefined && !deepEquals(formData[name], details.default);
        if (!modified && !schema.required?.includes(name) && !invalidInputs.has(`root_${name}`)) continue;
      }
    }
    if (!groups.has(group)) groups.set(group, []);
    groups.get(group)!.push(item);
  }

  return (
    <>
      {description}
      {!groups.size && (
        <p role="status" className="m-0 py-3 text-sm text-ink-muted">
          {query ? 'No parameters match your search.' : 'Show hidden parameters to see more.'}
        </p>
      )}
      {[...groups].map(([group, entries]) => (
        <details key={`${group}-${query}`} open className="border-b border-border-hairline last:border-0">
          <summary className="py-2 text-sm font-semibold text-ink [overflow-wrap:anywhere]">
            {group} <span className="ml-1 font-mono text-xs font-normal text-ink-muted">{entries.length}</span>
          </summary>
          <ul className="m-0 list-none divide-y divide-border-hairline p-0">
            {entries.map(({ name, status, hidden, choices, details }) => {
              const field = schema.properties?.[name];
              const editable = status === 'editable';
              const listed = editable && isPlainObject(field)
                ? choices?.filter(choice => !rjsfValidator.isValid(field, choice, schema))
                : choices;
              return (
                <li key={name} className="py-2 text-xs text-ink-muted [overflow-wrap:anywhere]">
                  <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
                    {(!editable || !!details?.title) && <code className="text-ink">--{name}</code>}
                    {hidden && <span>Hidden upstream</span>}
                    {editable && details?.default !== undefined && (
                      <span>Default <code>{JSON.stringify(details.default)}</code></span>
                    )}
                    {!editable && <span>{reasons[status]}</span>}
                  </div>
                  {editable && controls.get(name)}
                  {!!listed?.length && (
                    <div className="mt-1 flex flex-wrap items-baseline gap-x-2 gap-y-1">
                      <span>{editable ? 'Excluded by this Pack' : 'Upstream choices'}</span>
                      {listed.map(choice => <code key={choice} className="rounded bg-surface-inset px-1 text-ink">{choice}</code>)}
                    </div>
                  )}
                </li>
              );
            })}
          </ul>
        </details>
      ))}
    </>
  );
}
