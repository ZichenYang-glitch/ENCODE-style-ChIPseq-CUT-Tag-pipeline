import type { FieldTemplateProps, ObjectFieldTemplateProps, WidgetProps } from '@rjsf/utils';

function TextWidget({ id, value, required, disabled, readonly, autofocus, onChange, onBlur, onFocus, schema }: WidgetProps) {
  const numeric = schema.type === 'number' || schema.type === 'integer';
  return (
    <input
      id={id}
      className="input"
      type={numeric ? 'number' : 'text'}
      step={schema.type === 'integer' ? 1 : 'any'}
      value={value ?? ''}
      required={required}
      disabled={disabled}
      readOnly={readonly}
      autoFocus={autofocus}
      onChange={(event) => {
        const text = event.target.value;
        onChange(text === '' ? undefined : numeric ? Number(text) : text);
      }}
      onBlur={(event) => onBlur(id, event.target.value)}
      onFocus={(event) => onFocus(id, event.target.value)}
    />
  );
}

function TextareaWidget({ id, value, required, disabled, readonly, onChange, onBlur, onFocus }: WidgetProps) {
  return <textarea id={id} className="input min-h-24 font-mono" value={value ?? ''} required={required} disabled={disabled} readOnly={readonly} onChange={(event) => onChange(event.target.value)} onBlur={(event) => onBlur(id, event.target.value)} onFocus={(event) => onFocus(id, event.target.value)} />;
}

function SelectWidget({ id, value, required, disabled, onChange, options }: WidgetProps) {
  return <select id={id} className="input" value={value ?? ''} required={required} disabled={disabled} onChange={(event) => { const option = options.enumOptions?.find((item) => String(item.value) === event.target.value); onChange(option?.value); }}><option value="">Select…</option>{options.enumOptions?.map((option) => <option key={String(option.value)} value={String(option.value)}>{option.label}</option>)}</select>;
}

function CheckboxWidget({ id, value, required, disabled, onChange, onBlur, onFocus }: WidgetProps) {
  return <input id={id} className="size-5 accent-accent" type="checkbox" checked={Boolean(value)} required={required} disabled={disabled} onChange={(event) => onChange(event.target.checked)} onBlur={(event) => onBlur(id, event.target.checked)} onFocus={(event) => onFocus(id, event.target.checked)} />;
}

function FieldTemplate({ id, label, required, description, errors, children, displayLabel, schema }: FieldTemplateProps) {
  return (
    <div className="mb-3" data-field={id}>
      {displayLabel && schema.type !== 'boolean' && <label htmlFor={id}>{label}{required && <span className="text-status-failed"> *</span>}</label>}
      {displayLabel && schema.type === 'boolean' && <label htmlFor={id} className="flex items-center gap-2 text-sm text-ink">{children}<span>{label}{required && <span className="text-status-failed"> *</span>}</span></label>}
      {schema.type === 'boolean' ? null : children}
      {description}
      {errors}
    </div>
  );
}

function ObjectFieldTemplate({ title, description, properties, fieldPathId }: ObjectFieldTemplateProps) {
  const isRoot = fieldPathId.$id === 'root';
  if (isRoot) return <>{title && <h3 className="mt-0 text-sm">{title}</h3>}{description}{properties.map((property) => property.content)}</>;
  return <fieldset><legend>{title}</legend>{description}{properties.map((property) => property.content)}</fieldset>;
}

export const workbenchRjsf = {
  widgets: {
    TextWidget,
    TextareaWidget,
    SelectWidget,
    CheckboxWidget,
    NumberWidget: TextWidget,
    IntegerWidget: TextWidget,
  },
  templates: { FieldTemplate, ObjectFieldTemplate },
};
