'use strict';
// Public blog: allow crawling, but persistently opt out of search indexing.
require('../tools/lib/search-policy.cjs').install(hexo);
