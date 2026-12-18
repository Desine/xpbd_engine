#pragma once
#include "glm/glm.hpp"
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>

namespace xpbd
{

struct AABB
{
    float l, r, b, t;
    uint32_t layer, mask;

    bool intersects(const AABB &other) const noexcept
    {
        return !(r < other.l || l > other.r || t < other.b || b > other.t);
    }
    bool layer_mask_collide(const AABB &other) const noexcept
    {
        return (mask & other.layer) || (other.mask & layer);
    }
    bool collide(const AABB &other) const noexcept
    {
        return intersects(other) && layer_mask_collide(other);
    }

    AABB get_intersection(const AABB &o) const noexcept
    {
        return {
            std::max(l, o.l),
            std::min(r, o.r),
            std::max(b, o.b),
            std::min(t, o.t),
            0, 0};
    }

    bool contains_point(const glm::vec2 &point) const noexcept
    {
        return point.x >= l && point.x <= r && point.y >= b && point.y <= t;
    }
};

class SpatialHashAABB
{
public:
    float invCellSize;
    size_t tableMask;

    struct Bucket
    {
        uint32_t gen = 0;
        std::vector<size_t> ids;
    };

    std::vector<Bucket> buckets;
    std::vector<AABB> aabbs;
    
    mutable std::vector<uint32_t> query_stamp;
    mutable uint32_t current_query = 0;
    uint32_t current_gen = 1;

    // tableSize ОБЯЗАТЕЛЬНО степень двойки, например: 1024, 2048, 4096
    explicit SpatialHashAABB(float cellSize = 5.0f, size_t tableSize = 2048, size_t bucketReserve = 32, size_t maxObjectsReserve = 512)
        : invCellSize(1.0f / cellSize), tableMask(tableSize - 1)
    {
        buckets.resize(tableSize);
        for (auto &b : buckets)
        {
            b.ids.reserve(bucketReserve);
        }
        aabbs.reserve(maxObjectsReserve);
        query_stamp.reserve(maxObjectsReserve);
    }

    void clear() noexcept
    {
        ++current_gen;
        if (current_gen == 0)
        {
            for (auto &b : buckets)
                b.gen = 0;
            current_gen = 1;
        }
    }

    void prepare(size_t max_aabbs)
    {
        if (aabbs.size() < max_aabbs)
        {
            aabbs.resize(max_aabbs);
            query_stamp.resize(max_aabbs, 0);
        }
    }

    void add_aabb(const AABB &aabb, size_t polygon_index)
    {
        if (polygon_index >= aabbs.size())
        {
            aabbs.resize(polygon_index + 1);
            query_stamp.resize(polygon_index + 1, 0);
        }
        aabbs[polygon_index] = aabb;

        int startX, endX, startY, endY;
        get_cell_range(aabb, startX, endX, startY, endY);

        for (int cy = startY; cy <= endY; ++cy)
        {
            for (int cx = startX; cx <= endX; ++cx)
            {
                Bucket &bucket = buckets[hash_coords(cx, cy)];
                if (bucket.gen != current_gen)
                {
                    bucket.gen = current_gen;
                    bucket.ids.clear();
                }
                bucket.ids.push_back(polygon_index);
            }
        }
    }

    void get_overlapping_aabb_indices(std::vector<size_t> &out, const AABB &aabb, size_t exclude_index = -1) const
    {
        out.clear();
        next_query_stamp();

        int startX, endX, startY, endY;
        get_cell_range(aabb, startX, endX, startY, endY);

        for (int y = startY; y <= endY; ++y)
        {
            for (int x = startX; x <= endX; ++x)
            {
                const Bucket &bucket = buckets[hash_coords(x, y)];
                if (bucket.gen != current_gen)
                    continue;

                for (size_t id : bucket.ids)
                {
                    if (id == exclude_index || query_stamp[id] == current_query)
                        continue;
                    query_stamp[id] = current_query;

                    if (aabb.collide(aabbs[id]))
                    {
                        out.push_back(id);
                    }
                }
            }
        }
    }

private:
    inline size_t hash_coords(int x, int y) const noexcept
    {
        // Классический пространственный хеш Тёшнера (Teschner) для 2D
        const uint32_t h = (static_cast<uint32_t>(x) * 73856093u) ^ (static_cast<uint32_t>(y) * 19349663u);
        return static_cast<size_t>(h) & tableMask;
    }

    inline void get_cell_range(const AABB &aabb,
                               int &startX, int &endX,
                               int &startY, int &endY) const noexcept
    {
        startX = static_cast<int>(std::floor(aabb.l * invCellSize));
        endX = static_cast<int>(std::floor(aabb.r * invCellSize));
        startY = static_cast<int>(std::floor(aabb.b * invCellSize));
        endY = static_cast<int>(std::floor(aabb.t * invCellSize));
    }

    inline void next_query_stamp() const noexcept
    {
        ++current_query;
        if (current_query == 0)
        {
            std::fill(query_stamp.begin(), query_stamp.end(), 0);
            current_query = 1;
        }
    }
};
} // namespace xpbd
