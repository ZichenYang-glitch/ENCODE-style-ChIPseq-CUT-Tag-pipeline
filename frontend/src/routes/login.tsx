import { useState, type FormEvent } from 'react';
import { useLocation, useNavigate } from 'react-router-dom';
import { Dna } from 'lucide-react';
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
  if (principal) return <Button className="m-8" onClick={() => void navigate('/workflows')}>Continue to HelixWeave</Button>;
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
  return <main className="grid min-h-screen place-items-center bg-canvas p-4"><form className="panel w-full max-w-sm p-5" onSubmit={(event) => void submit(event)}><Dna className="text-accent" aria-hidden="true" /><h1 className="mb-1 text-lg font-semibold">HelixWeave</h1><p className="mt-0 text-sm text-ink-muted">Local scientific control plane · Lab Day / Dark Room available after sign-in.</p><label className="label" htmlFor="username">Username</label><input id="username" className="input mb-3" autoComplete="username" value={username} onChange={(event) => setUsername(event.target.value)} required /><label className="label" htmlFor="password">Password</label><input id="password" className="input mb-3" type="password" autoComplete="current-password" value={password} onChange={(event) => setPassword(event.target.value)} required />{error && <p role="alert" className="notice notice-error">{error}</p>}<Button className="mt-2 w-full" variant="primary" disabled={pending} type="submit">{pending ? 'Signing in…' : 'Sign in'}</Button></form></main>;
}
