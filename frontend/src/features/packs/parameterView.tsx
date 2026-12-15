import type { RJSFSchema } from '@rjsf/utils';
import { Search } from 'lucide-react';
import { useId } from 'react';
import { readParameterCatalog, type Parameter } from '../../contracts/parameterCatalog';

export const parameterReasons = {
  fixed: 'Fixed by this Pack',
  reference: 'Supplied by the reference profile',
  managed: 'Managed by the site',
  unmapped: 'Not exposed by this Pack',
};

export function parameterQuery(search: string) {
  return search.trim().replace(/^--/, '').toLowerCase();
}

export function matchesParameter({ name, group }: Parameter, query: string, title: unknown) {
  return [name, group, title].some(text => typeof text === 'string' && text.toLowerCase().includes(query));
}

export function ParameterSearch({ value, onChange, catalog = true, summary }: {
  value: string;
  onChange: (value: string) => void;
  catalog?: boolean;
  summary?: string;
}) {
  const id = useId();
  return (
    <>
      <div className="mb-1.5 flex flex-wrap justify-between gap-1 text-xs text-ink-muted">
        <label htmlFor={id} className="font-medium">Parameter search</label>
        {summary && <span role="status">{summary}</span>}
      </div>
      <div className="relative">
        <Search className="pointer-events-none absolute left-2.5 top-2.5 text-ink-muted" aria-hidden size={15} />
        <input id={id} type="search" className="input !pl-8" autoComplete="off"
          placeholder={catalog ? 'Search --name, title or group, including hidden…' : 'Filter parameter key or title…'}
          value={value} onChange={event => onChange(event.target.value)} />
      </div>
    </>
  );
}

export function projectedParameters(schema: RJSFSchema) {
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
  return [...parameters.values()];
}
