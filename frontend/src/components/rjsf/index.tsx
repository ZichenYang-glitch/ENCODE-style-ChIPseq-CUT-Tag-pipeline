import type { FieldErrorProps, FieldTemplateProps, ObjectFieldTemplateProps, WidgetProps } from '@rjsf/utils';

function TextWidget({ id, value, required, disabled, readonly, autofocus, onChange, onBlur, onFocus, schema }: WidgetProps) {
  const numeric = schema.type === 'number' || schema.type === 'integer';
  return (
    <input
      id={id}
      className={numeric ? 'input font-mono tnum' : 'input'}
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
  return (
    <textarea
      id={id}
      className="input min-h-24 font-mono"
      value={value ?? ''}
      required={required}
      disabled={disabled}
      readOnly={readonly}
      onChange={(event) => onChange(event.target.value)}
      onBlur={(event) => onBlur(id, event.target.value)}
      onFocus={(event) => onFocus(id, event.target.value)}
    />
  );
}

function SelectWidget({ id, value, required, disabled, onChange, options }: WidgetProps) {
  return (
    <select
      id={id}
      className="input"
      value={value ?? ''}
      required={required}
      disabled={disabled}
      onChange={(event) => {
        const option = options.enumOptions?.find((item) => String(item.value) === event.target.value);
        onChange(option?.value);
      }}
    >
      <option value="">Select…</option>
      {options.enumOptions?.map((option) => (
        <option key={String(option.value)} value={String(option.value)}>
          {option.label}
        </option>
      ))}
    </select>
  );
}

function CheckboxWidget({ id, value, required, disabled, onChange, onBlur, onFocus }: WidgetProps) {
  return (
    <input
      id={id}
      className="size-4 shrink-0 accent-accent"
      type="checkbox"
      checked={Boolean(value)}
      required={required}
      disabled={disabled}
      onChange={(event) => onChange(event.target.checked)}
      onBlur={(event) => onBlur(id, event.target.checked)}
      onFocus={(event) => onFocus(id, event.target.checked)}
    />
  );
}

function FieldErrorTemplate({ fieldPathId, errors = [] }: FieldErrorProps) {
  if (errors.length === 0) return null;
  return (
    <ul id={`${fieldPathId.$id}__error`} role="alert" className="error-detail m-0 mt-1 list-none space-y-0.5 p-0 text-xs text-status-failed">
      {errors.map((error, index) => (
        <li key={`${index}-${String(error)}`} className="flex items-start gap-1.5">
          <span aria-hidden="true" className="font-mono font-semibold">×</span>
          <span>{error}</span>
        </li>
      ))}
    </ul>
  );
}

function FieldTemplate({ id, label, required, description, errors, children, displayLabel, schema, rawErrors }: FieldTemplateProps) {
  const isBoolean = schema.type === 'boolean';
  const hasErrors = Boolean(rawErrors && rawErrors.length > 0);
  const resolvedLabel = label || (typeof schema.title === 'string' ? schema.title : '');
  return (
    <div
      className={`mb-3.5 ${hasErrors ? 'rounded-md border border-status-failed/60 bg-status-failed/5 p-2.5' : ''}`}
      data-field={id}
    >
      {isBoolean ? (
        <label
          htmlFor={id}
          className="flex min-h-8 cursor-pointer items-center gap-2.5 rounded-md border border-border-hairline bg-surface-inset/60 px-2.5 py-1.5 text-sm font-medium text-ink transition-colors hover:border-border-strong"
        >
          {children}
          <span className="leading-snug">
            {resolvedLabel}
            {required && <span className="text-status-failed"> *</span>}
          </span>
        </label>
      ) : (
        <>
          {displayLabel && (
            <label htmlFor={id} className="mb-1 block text-xs font-medium text-ink-muted">
              {label}
              {required && <span className="text-status-failed"> *</span>}
            </label>
          )}
          {children}
        </>
      )}
      {description}
      {errors}
    </div>
  );
}

function ObjectFieldTemplate({ title, description, properties, fieldPathId }: ObjectFieldTemplateProps) {
  const isRoot = fieldPathId.$id === 'root';
  if (isRoot) {
    return (
      <>
        {title && <h3 className="mb-3 mt-0 border-b border-border-hairline pb-1.5 text-xs font-semibold uppercase tracking-wider text-ink-muted">{title}</h3>}
        {description}
        {properties.map((property) => property.content)}
      </>
    );
  }
  return (
    <fieldset id={fieldPathId.$id} className="scroll-mt-4">
      <legend>{title}</legend>
      {description}
      {properties.map((property) => property.content)}
    </fieldset>
  );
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
  templates: { FieldTemplate, FieldErrorTemplate, ObjectFieldTemplate },
};
