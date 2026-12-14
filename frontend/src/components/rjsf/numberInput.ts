// Number inputs do not expose selectionStart or even a value for "1e".
// Read the displayed digits around the caret. A partial selection is consumed
// here and its replacement is applied in the text editor below.
function numberSelection(input: HTMLInputElement) {
  const selection = input.ownerDocument.getSelection();
  if (!selection?.modify || input.ownerDocument.activeElement !== input) return;
  const selected = selection.toString();
  if (selected && selected === input.value) return { left: '', right: '', partial: false };
  if (selected) selection.modify('move', 'backward', 'character');
  selection.modify('extend', 'backward', 'lineboundary');
  const left = selection.toString();
  selection.modify('extend', 'forward', 'lineboundary');
  const rest = selection.toString();
  if (rest) selection.modify('move', 'backward', 'character');
  return { left, right: rest.slice(selected.length), partial: selected.length > 0 };
}

// Permit native intermediate input such as "-", "1." and "1e-". The
// ordinary input handler still checks badInput, range and decimal fidelity.
const editable = /^-?(?:\.|(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d*)?)?$/;

// Chromium can drop a character (or an entire paste) without firing input
// or setting badInput. Keep unrepresentable edits in a plain text control.
export function guardNumberInput(input: HTMLInputElement, edit: (text: string, caret: number) => void) {
  function beforeInput(event: InputEvent) {
    if (!event.inputType.startsWith('insert') || !event.cancelable) return;
    const fragment = event.data ?? event.dataTransfer?.getData('text/plain');
    if (!fragment || /^\d+$/.test(fragment)) return;
    if (input.type === 'text') {
      // Even single-line text inputs strip newlines from pasted text.
      if (!/[\r\n]/.test(fragment)) return;
      const left = input.value.slice(0, input.selectionStart ?? 0);
      event.preventDefault();
      edit(left + fragment + input.value.slice(input.selectionEnd ?? 0), left.length + fragment.length);
      return;
    }
    const selection = numberSelection(input);
    const left = selection?.left ?? input.value;
    const text = left + fragment + (selection?.right ?? '');
    if (!selection?.partial && editable.test(text)) return;
    event.preventDefault();
    edit(text, left.length + fragment.length);
  }
  input.addEventListener('beforeinput', beforeInput);
  return () => input.removeEventListener('beforeinput', beforeInput);
}

export function badNumberText(input: HTMLInputElement) {
  const selection = numberSelection(input);
  return selection ? selection.left + selection.right : '';
}
