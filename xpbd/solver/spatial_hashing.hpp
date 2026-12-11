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
    
    mutable std::vector<uint32_t> queryStamp;
    mutable uint32_t currentQuery = 0;
    uint32_t currentGen = 1;

    // tableSize ОБЯЗАТЕЛЬНО степень двойки (например, 1024, 2048, 4096)
    explicit SpatialHashAABB(float cellSize = 5.0f, size_t tableSize = 2048, size_t bucketReserve = 32, size_t maxObjectsReserve = 512)
        : invCellSize(1.0f / cellSize), tableMask(tableSize - 1)
    {
        buckets.resize(tableSize);
        for (auto &b : buckets)
        {
            b.ids.reserve(bucketReserve);
        }
        aabbs.reserve(maxObjectsReserve);
        queryStamp.reserve(maxObjectsReserve);
    }

    // Очистка за O(1) — без освобождения памяти
    void clear() noexcept
    {
        ++currentGen;
        if (currentGen == 0) // Защита от переполнения uint32_t раз в ~4 млрд шагов
        {
            for (auto &b : buckets)
                b.gen = 0;
            currentGen = 1;
        }
    }

    // Подготовка буфера под текущее количество полигонов (вызывать перед циклом add_aabb)
    void prepare(size_t maxIdCount)
    {
        if (aabbs.size() < maxIdCount)
        {
            aabbs.resize(maxIdCount);
            queryStamp.resize(maxIdCount, 0);
        }
    }

    // id должен быть плотным индексом от 0 до polygonCount - 1 (как в твоем World::step)
    void add_aabb(const AABB &aabb, size_t id)
    {
        if (id >= aabbs.size())
        {
            aabbs.resize(id + 1);
            queryStamp.resize(id + 1, 0);
        }
        aabbs[id] = aabb;

        int startX, endX, startY, endY;
        get_cell_range(aabb, startX, endX, startY, endY);

        for (int cy = startY; cy <= endY; ++cy)
        {
            for (int cx = startX; cx <= endX; ++cx)
            {
                Bucket &bucket = buckets[hash_coords(cx, cy)];
                if (bucket.gen != currentGen)
                {
                    bucket.gen = currentGen;
                    bucket.ids.clear();
                }
                bucket.ids.push_back(id);
            }
        }
    }

    void get_overlapping_aabb_ids(std::vector<size_t> &out, const AABB &aabb) const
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
                if (bucket.gen != currentGen)
                    continue;

                for (size_t id : bucket.ids)
                {
                    if (queryStamp[id] == currentQuery)
                        continue;
                    queryStamp[id] = currentQuery;

                    if (aabb.collide(aabbs[id]))
                    {
                        out.push_back(id);
                    }
                }
            }
        }
    }

    void get_overlapping_aabb_ids_excludeId(std::vector<size_t> &out, const AABB &aabb, size_t excludeId) const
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
                if (bucket.gen != currentGen)
                    continue;

                for (size_t id : bucket.ids)
                {
                    if (id == excludeId || queryStamp[id] == currentQuery)
                        continue;
                    queryStamp[id] = currentQuery;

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
        ++currentQuery;
        if (currentQuery == 0)
        {
            std::fill(queryStamp.begin(), queryStamp.end(), 0);
            currentQuery = 1;
        }
    }
};
} // namespace xpbd
