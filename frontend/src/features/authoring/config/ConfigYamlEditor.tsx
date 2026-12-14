import { yaml } from '@codemirror/lang-yaml';
import CodeMirror from '@uiw/react-codemirror';
import { useTheme } from '../../../app/theme';

const extensions = [yaml()];

export default function ConfigYamlEditor({ value, readOnly, onChange }: {
  value: string; readOnly: boolean; onChange: (text: string) => void;
}) {
  const { theme } = useTheme();
  return (
    <CodeMirror
      aria-label="Config YAML editor"
      theme={theme === 'dark-room' ? 'dark' : 'light'}
      value={value}
      readOnly={readOnly}
      extensions={extensions}
      height="28rem"
      onChange={onChange}
    />
  );
}
