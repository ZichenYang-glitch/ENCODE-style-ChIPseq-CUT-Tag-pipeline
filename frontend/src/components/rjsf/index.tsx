import type { FieldErrorProps, FieldTemplateProps, ObjectFieldTemplateProps, WidgetProps } from '@rjsf/utils';
import { createContext, useContext, useLayoutEffect, useRef, useState } from 'react';
import type { InvalidInput } from '../../contracts/draft';
import { isExactJsonNumber } from '../../contracts/jsonSafety';
import { badNumberText, guardNumberInput } from './numberInput';

const FieldPathContext = createContext<readonly (string | number)[] | null>(null);

function samePath(a: readonly string[], b: readonly string[]) {
  return a.length === b.length && a.every((part, i) => part === b[i]);
}

/**
 * Focus the interactive control inside the rendered RJSF field whose
 * `fieldPathId.path` matches `segments`, opening any collapsed `<details>`.
 */
export function focusFieldByPath(container: HTMLElement, segments: readonly string[]): boolean {
  if (segments.length === 0) return false;
  const targetPath = JSON.stringify(segments);
  const wrapper = Array.from(container.querySelectorAll<HTMLElement>('[data-field-path]'))
    .find((node) => node.dataset.fieldPath === targetPath);
  if (!wrapper) return false;
  for (let parent: HTMLElement | null = wrapper; parent && parent !== container; parent = parent.parentElement) {
    if (parent instanceof HTMLDetailsElement) parent.open = true;
  }
  const control = wrapper.querySelector<HTMLElement>(
    'input:not(:disabled), select:not(:disabled), textarea:not(:disabled), button:not(:disabled)',
  );
  const target = control ?? wrapper;
  if (!target.matches('input, select, textarea, button, a[href], [contenteditable="true"]')) {
    target.tabIndex = -1;
  }
  target.focus();
  target.scrollIntoView?.({ block: 'center' });
  return true;
}

export const DraftInputContext = createContext<{
  invalidInputs: ReadonlyMap<string, InvalidInput>;
  invalidInputPaths?: ReadonlyMap<string, readonly string[]>;
  setInvalidInput: (id: string, input?: InvalidInput, path?: readonly string[]) => void;
}>({ invalidInputs: new Map(), setInvalidInput: () => undefined });

function TextWidget({ id, value, required, disabled, readonly, autofocus, onChange, onBlur, onFocus, schema }: WidgetProps) {
  const numeric = schema.type === 'number' || schema.type === 'integer';
  const fieldPath = useContext(FieldPathContext);
  const scope = id === 'options' || id.startsWith('options_') ? 'options' : 'config';
  const fullPath = fieldPath ? [scope, ...fieldPath.map(String)] : undefined;
  const { invalidInputs, invalidInputPaths, setInvalidInput } = useContext(DraftInputContext);
  let invalidKey: string | undefined;
  let invalid: InvalidInput | undefined;
  if (fullPath && invalidInputPaths) {
    for (const [key, entryPath] of invalidInputPaths) {
      if (samePath(entryPath, fullPath)) {
        invalidKey = key;
        invalid = invalidInputs.get(key);
        break;
      }
    }
    if (!invalid && invalidInputs.has(id) && !invalidInputPaths.has(id)) {
      invalidKey = id;
      invalid = invalidInputs.get(id);
    }
  } else {
    invalid = invalidInputs.get(id);
    invalidKey = invalid ? id : undefined;
  }
  const control = useRef<HTMLInputElement>(null);
  const caret = useRef<number | null>(null);
  const [editingText, setEditingText] = useState(() => invalid?.editor ? invalid.text : undefined);
  const textMode = editingText !== undefined || invalid?.editor === 'text';
  const integer = schema.type === 'integer';
  const message = integer
    ? 'Enter a whole number within the safe integer range.'
    : 'Enter a complete number that can be saved without rounding.';

  function editNumber(text: string, editor?: InvalidInput['editor']) {
    // Keep the caret and intermediate spellings (e.g. "0.") while correcting
    // a rejected insertion. Return to the native number control on blur.
    if (editor === 'text') setEditingText(text);
    const number = text === '' ? undefined : Number(text);
    if (editor === 'badInput' || (number !== undefined &&
        (!isExactJsonNumber(text, number) || (integer && !Number.isInteger(number))))) {
      setInvalidInput(invalidKey ?? id, { text, message, editor }, fullPath);
      return;
    }
    setInvalidInput(invalidKey ?? id, undefined, fullPath);
    onChange(number);
  }

  useLayoutEffect(() => {
    if (!numeric || !control.current) return;
    if (caret.current !== null && textMode) {
      control.current.setSelectionRange(caret.current, caret.current);
      caret.current = null;
    }
    return guardNumberInput(control.current, (text, position) => {
      caret.current = position;
      editNumber(text, 'text');
    });
  });

  return (
    <>
      <input
        ref={control}
        id={id}
        className={numeric ? 'input font-mono tnum' : 'input'}
        type={numeric && !textMode ? 'number' : 'text'}
        inputMode={numeric ? 'decimal' : undefined}
        step={schema.type === 'integer' ? 1 : 'any'}
        value={invalid?.editor === 'badInput' && !textMode ? '' : invalid?.text ?? editingText ?? value ?? ''}
        aria-invalid={invalid ? true : undefined}
        aria-describedby={invalid ? `${id}__number` : undefined}
        required={required}
        disabled={disabled}
        readOnly={readonly}
        autoFocus={autofocus}
        onChange={numeric ? undefined : (event) => onChange(event.target.value || undefined)}
        onInput={numeric ? ({ currentTarget: input }) => {
          // Both incomplete exponents and intentional clears expose value="".
          if (input.validity.badInput) editNumber(badNumberText(input), 'badInput');
          else editNumber(input.value, textMode ? 'text' : undefined);
        } : undefined}
        onBlur={(event) => {
          setEditingText(undefined);
          onBlur(id, event.target.value);
        }}
        onFocus={(event) => onFocus(id, event.target.value)}
      />
      {invalid && <p id={`${id}__number`} role="alert" className="mt-1 text-xs text-status-failed">{invalid.message}</p>}
    </>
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
      role="switch"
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

function FieldTemplate({ id, fieldPathId, label, required, description, errors, children, displayLabel, schema, rawErrors }: FieldTemplateProps) {
  const isBoolean = schema.type === 'boolean';
  const hasErrors = Boolean(rawErrors && rawErrors.length > 0);
  const resolvedLabel = label || (typeof schema.title === 'string' ? schema.title : '');
  return (
    <div
      className={`mb-3.5 ${hasErrors ? 'rounded-md border border-status-failed/60 bg-status-failed/5 p-2.5' : ''}`}
      data-field={id}
      data-field-path={JSON.stringify(fieldPathId.path.map(String))}
    >
      <FieldPathContext.Provider value={fieldPathId.path}>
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
      </FieldPathContext.Provider>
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
