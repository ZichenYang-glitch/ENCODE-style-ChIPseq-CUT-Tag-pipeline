import { useMemo } from 'react';
import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { RouterProvider } from 'react-router-dom';
import { Toaster } from 'sonner';
import { AuthProvider } from './auth';
import { AgentProvider } from './agent-context';
import { ThemeProvider } from './theme';
import { createAppRouter } from './router';

const defaultQueryClient = new QueryClient({
  defaultOptions: { queries: { retry: 1, refetchOnWindowFocus: false, staleTime: 15_000 } },
});

export function Providers({ queryClient = defaultQueryClient }: { queryClient?: QueryClient }) {
  const router = useMemo(() => createAppRouter(), []);
  return (
    <QueryClientProvider client={queryClient}>
      <ThemeProvider>
        <AuthProvider>
          <AgentProvider>
            <RouterProvider router={router} />
            <Toaster position="bottom-right" closeButton />
          </AgentProvider>
        </AuthProvider>
      </ThemeProvider>
    </QueryClientProvider>
  );
}
