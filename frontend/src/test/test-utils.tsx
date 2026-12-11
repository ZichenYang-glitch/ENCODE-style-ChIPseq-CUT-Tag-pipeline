import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { render, type RenderOptions } from '@testing-library/react';
import type { ReactElement, ReactNode } from 'react';
import { MemoryRouter } from 'react-router-dom';
import { ThemeProvider } from '../app/theme';
import { AgentProvider } from '../app/agent-context';

export function createTestQueryClient() {
  return new QueryClient({ defaultOptions: { queries: { retry: false }, mutations: { retry: false } } });
}

export function TestProviders({ children, route = '/' }: { children: ReactNode; route?: string }) {
  return <QueryClientProvider client={createTestQueryClient()}><ThemeProvider><AgentProvider><MemoryRouter initialEntries={[route]}>{children}</MemoryRouter></AgentProvider></ThemeProvider></QueryClientProvider>;
}

export function renderWithProviders(ui: ReactElement, options: RenderOptions & { route?: string } = {}) {
  const { route, ...renderOptions } = options;
  return render(ui, { wrapper: ({ children }) => <TestProviders route={route}>{children}</TestProviders>, ...renderOptions });
}
