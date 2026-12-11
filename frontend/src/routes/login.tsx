import { useState, type FormEvent } from 'react';
import { useLocation, useNavigate } from 'react-router-dom';
import { Dna, ShieldCheck } from 'lucide-react';
import { useAuth } from '../app/auth';
import { Button } from '../components/ui/button';

export function LoginPage() {
  const { login, principal } = useAuth();
  const navigate = useNavigate();
  const location = useLocation();
  const [username, setUsername] = useState('');
  const [password, setPassword] = useState('');
  const [error, setError] = useState<string | null>(null);
  const [pending, setPending] = useState(false);

  if (principal) {
    return (
      <main className="grid min-h-screen place-items-center bg-canvas p-4">
        <div className="panel w-full max-w-sm p-6 text-center">
          <Dna className="mx-auto mb-2 text-accent" aria-hidden="true" size={24} />
          <p className="mb-4 text-sm text-ink-muted">Signed in as <code className="metric-chip">{principal.username}</code>.</p>
          <Button variant="primary" onClick={() => void navigate('/workflows')}>Continue to HelixWeave</Button>
        </div>
      </main>
    );
  }

  const submit = async (event: FormEvent) => {
    event.preventDefault();
    setPending(true);
    setError(null);
    try {
      await login(username, password);
      const from = (location.state as { from?: string } | null)?.from ?? '/workflows';
      await navigate(from);
    } catch {
      setError('Login failed. Credentials were not stored by the workbench.');
    } finally {
      setPending(false);
    }
  };

  return (
    <main className="grid min-h-screen place-items-center bg-canvas p-4">
      <form className="panel-elevated w-full max-w-sm overflow-hidden" onSubmit={(event) => void submit(event)}>
        <div className="border-b border-border-hairline bg-surface-inset/50 px-5 py-4">
          <div className="flex items-center gap-2 text-accent">
            <Dna aria-hidden="true" size={20} />
            <span className="font-mono text-xs font-semibold uppercase tracking-wider">Precision Scientific Instrument</span>
          </div>
          <h1 className="mb-0.5 mt-1.5 text-lg font-semibold tracking-tight text-ink">HelixWeave</h1>
          <p className="m-0 text-xs text-ink-muted">Local scientific control plane · Lab Day / Dark Room available after sign-in.</p>
        </div>
        <div className="space-y-3 p-5">
          <div>
            <label className="label" htmlFor="username">Username</label>
            <input id="username" className="input" autoComplete="username" value={username} onChange={(event) => setUsername(event.target.value)} required />
          </div>
          <div>
            <label className="label" htmlFor="password">Password</label>
            <input id="password" className="input" type="password" autoComplete="current-password" value={password} onChange={(event) => setPassword(event.target.value)} required />
          </div>
          {error && <p role="alert" className="notice notice-error">{error}</p>}
          <Button className="w-full" variant="primary" disabled={pending} type="submit">
            {pending ? 'Signing in…' : 'Sign in'}
          </Button>
          <p className="mb-0 flex items-center gap-1.5 text-[11px] text-ink-muted">
            <ShieldCheck aria-hidden="true" size={13} className="shrink-0 text-accent" />
            <span>Same-origin HttpOnly Cookie + CSRF session · zero external auth requests</span>
          </p>
        </div>
      </form>
    </main>
  );
}
