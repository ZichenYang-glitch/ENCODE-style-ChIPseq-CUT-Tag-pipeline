import { createContext, useCallback, useContext, useEffect, useMemo, type ReactNode } from 'react';
import { onlineManager, useQuery, useQueryClient } from '@tanstack/react-query';
import { fetchSessionState, login as loginRequest, logout as logoutRequest, type AuthPrincipal, type SessionState } from '../api/authClient';

export interface AuthContextValue {
  loading: boolean;
  setupRequired: boolean;
  principal: AuthPrincipal | null;
  login: (username: string, password: string) => Promise<void>;
  logout: () => Promise<void>;
}

const AuthContext = createContext<AuthContextValue | null>(null);
export const sessionKey = ['auth', 'session'] as const;

export function AuthProvider({ children }: { children: ReactNode }) {
  const queryClient = useQueryClient();
  const session = useQuery({
    queryKey: sessionKey, queryFn: fetchSessionState, retry: false, staleTime: 30_000, refetchOnReconnect: false,
  });
  const { refetch: verifySession } = session;
  useEffect(() => onlineManager.subscribe(online => {
    if (!online) {
      if (queryClient.getQueryState(sessionKey)?.fetchStatus !== 'fetching') return;
      // Replace the interrupted check without publishing the previous idle
      // snapshot. TanStack pauses the replacement until the next connection.
      void queryClient.cancelQueries({ queryKey: sessionKey, exact: true }, { silent: true, revert: false });
    }
    void verifySession({ cancelRefetch: false });
  }), [queryClient, verifySession]);

  const login = useCallback(async (username: string, password: string) => {
    await loginRequest(username, password);
    await queryClient.invalidateQueries({ queryKey: sessionKey });
  }, [queryClient]);
  const logout = useCallback(async () => {
    await logoutRequest();
    // Clearing the cache alone leaves mounted views showing the last principal.
    queryClient.setQueryData<SessionState>(sessionKey, {
      ok: true, setup_required: false, authenticated: false, principal: null,
    });
    queryClient.clear();
  }, [queryClient]);
  const value = useMemo<AuthContextValue>(() => ({
    loading: session.isPending,
    setupRequired: session.data?.setup_required ?? false,
    principal: session.data?.authenticated ? session.data.principal : null,
    login,
    logout,
  }), [session.isPending, session.data, login, logout]);
  return <AuthContext.Provider value={value}>{children}</AuthContext.Provider>;
}

export function useAuth(): AuthContextValue {
  const value = useContext(AuthContext);
  if (!value) throw new Error('useAuth must be used inside AuthProvider');
  return value;
}
