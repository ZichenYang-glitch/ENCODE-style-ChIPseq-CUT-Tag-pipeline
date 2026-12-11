import type { RJSFSchema } from '@rjsf/utils';
import { isPlainObject } from './jsonSafety';

export function collectVisibleConfigPaths(schema: RJSFSchema, document: unknown): Set<string> {
  const visible = new Set<string>();
  const readPath = (path: string[]): unknown => {
    let value = document;
    for (const segment of path) value = isPlainObject(value) ? value[segment] : undefined;
    return value;
  };
  const visit = (node: RJSFSchema, prefix: string[]) => {
    for (const [key, child] of Object.entries(node.properties ?? {})) {
      if (!isPlainObject(child)) continue;
      const path = [...prefix, key];
      const condition = child['x-helixweave.visibleWhen'];
      if (condition !== undefined) {
        if (!isPlainObject(condition) || !Array.isArray(condition.path) ||
            !condition.path.every((segment) => typeof segment === 'string') ||
            readPath(condition.path as string[]) !== condition.equals) continue;
      }
      visible.add(path.join('.'));
      visit(child as RJSFSchema, path);
    }
  };
  visit(schema, []);
  return visible;
}

export function conditionalFieldsToClear(
  schema: RJSFSchema,
  previous: unknown,
  next: unknown,
  controllerPath: string[] = [],
): string[][] {
  if (!isPlainObject(previous) || !isPlainObject(next) || previous.enabled !== true || next.enabled !== false) {
    return [];
  }
  return Object.keys(schema.properties ?? {})
    .filter((key) => key !== 'enabled' && Object.prototype.hasOwnProperty.call(previous, key))
    .map((key) => [...controllerPath, key]);
}

export function clearConditionalFields(document: unknown, paths: readonly string[][]): unknown {
  if (!isPlainObject(document)) return document;
  const result = structuredClone(document);
  for (const path of paths) {
    let node: Record<string, unknown> = result;
    for (const segment of path.slice(0, -1)) {
      if (!isPlainObject(node[segment])) {
        node = {};
        break;
      }
      node = node[segment];
    }
    if (path.length > 0) delete node[path[path.length - 1]];
  }
  return result;
}
